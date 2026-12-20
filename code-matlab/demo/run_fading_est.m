function run_fading_est(varargin)
%RUN_FADING_EST  Этап 1: многолучевый канал с замираниями и оценка канала.
%
%   run_fading_est() использует параметры cfg_default.
%   run_fading_est('M', 16, 'numPaths', 6, 'numReal', 5, ...) переопределяет.
%
%   Сравнение оценщиков канала в многолучевом Rayleigh-канале:
%     - Истинный канал (опорная кривая, известная H).
%     - LS на пилотах + линейная интерполяция (дайджест (17), К9 (18)).
%     - LS на пилотах + линейная интерполяция + DFT-отсечение (К7 ур.(33)).
%   Эквалайзер - ZF или MMSE (К7 ур.(56)).
%
%   Вывод:
%     - кривые BER(Es/N0) и NMSE(Es/N0) для оценщиков,
%     - график АЧХ/ФЧХ канала,
%     - созвездия всех оценщиков на средней точке SNR,
%     - гистограмма NMSE по реализациям,
%     - шумовое усиление эквалайзера (для ZF/MMSE).
%
%   Модель SNR:
%     Данные и пилоты единичной мощности |X|^2=1, поэтому Es/N0 = 1/sigma2,
%     и при известном канале кривые совпадают с AWGN-эталоном (Этап 0).
%
%   Источники:
%     [К1] van de Beek (delay-domain, DFT-отсечение).
%     [К7] Cho et al. (LS, интерполяция, DFT-отсечение, эквалайзеры).
%     [К9] Coleri et al. (comb-LS, линейная интерполяция).
%
%   Пример:
%     run_fading_est('numPilots', 16, 'M', 16);

% ---------------------------------------------------------------------
% 1. Параметры
% ---------------------------------------------------------------------
cfg = cfg_default();
for i = 1:2:length(varargin)
    cfg.(varargin{i}) = varargin{i+1};
end

% Детерминированный seed для воспроизводимости (по умолчанию фиксирован).
if isfield(cfg, 'seed') && ~isempty(cfg.seed)
    rng(cfg.seed);
else
    rng(0);
end

N         = cfg.N;
Ncp       = cfg.Ncp;
M         = cfg.M;
k         = log2(M);
numPilots = cfg.numPilots;
nSymbols  = cfg.nSymbols;
snrDb     = cfg.snrDbGrid;
numReal   = 4;
if isfield(cfg, 'numReal'), numReal = cfg.numReal; end

% Пилотная схема (предвычисление индексов).
pilotIdx  = round(1 + (0:numPilots-1)* (N-1) / (numPilots-1));
Xp        = ones(numPilots, 1);
dataIdx   = setdiff(1:N, pilotIdx);
nDataBitPerSym = numel(dataIdx) * k;

% ---------------------------------------------------------------------
% 2. Накопители результатов
% ---------------------------------------------------------------------
nPts      = numel(snrDb);
nmseLin   = zeros(1, nPts);
nmseDft   = zeros(1, nPts);
nmseHist  = [];                      % посимвольные NMSE (для гистограммы)
accIdeal  = zeros(2, nPts);
accLin    = zeros(2, nPts);
accDft    = zeros(2, nPts);
noiseGainZF = [];                    % шумовое усиление ZF
noiseGainMM = [];

idxPlot   = ceil(nPts/3);
HtruePlot = [];
symsSax   = struct('ideal', [], 'lin', [], 'dft', []);

for r = 1:numReal
    H = channel_gen_fading(cfg);     % N x nSymbols

    for s = 1:nPts
        EsN0   = 10^(snrDb(s)/10);

        bTx   = randi([0 1], nDataBitPerSym, nSymbols);
        Xdata = zeros(N, nSymbols);
        Xdata(dataIdx, :) = mod_map(bTx, M);
        [X, ~, ~] = pilot_insert(Xdata, numPilots, M);

        xCp = ofdm_modulate(X, Ncp);
        yCp = channel_multipath(xCp, H, N, Ncp);
        w   = (randn(size(yCp)) + 1j*randn(size(yCp))) * sqrt(1/(2*EsN0));
        Y   = ofdm_demodulate(yCp + w, Ncp, N);

        Htrue = H;
        Hp    = est_ls_pilot(Y, Xp, pilotIdx);
        Hlin  = interp_linear(Hp, pilotIdx, N, 'hold');
        Hdft  = est_dft_trunc(Hlin, Ncp);

        % NMSE (по тонам данных, все символы).
        omegaMask = true(numel(dataIdx), 1);
        nmseLin(1,s) = nmseLin(1,s) + calc_nmse(Htrue(dataIdx,:), Hlin(dataIdx,:), omegaMask);
        nmseDft(1,s) = nmseDft(1,s) + calc_nmse(Htrue(dataIdx,:), Hdft(dataIdx,:), omegaMask);

        % Эквалайзер и демодуляция (три варианта H).
        for est = 1:3
            switch est
                case 1, Hest = Htrue;
                case 2, Hest = Hlin;
                case 3, Hest = Hdft;
            end
            if cfg.useMMSE
                Xhat = equalize_mmse(Y(dataIdx,:), Hest(dataIdx,:), 1/EsN0);
            else
                Xhat = equalize_zf(Y(dataIdx,:), Hest(dataIdx,:));
            end
            bRx  = demod_map(Xhat, M);
            [~, ne, nb] = calc_ber(bTx, bRx);
            switch est
                case 1, accIdeal(:,s) = accIdeal(:,s) + [ne; nb];
                case 2, accLin(:,s)   = accLin(:,s)   + [ne; nb];
                case 3, accDft(:,s)   = accDft(:,s)   + [ne; nb];
            end
        end

        % Шумовое усиление эквалайзера на tone данных.
        Hg = H(dataIdx,:);
        gainZF = mean(1 ./ abs(Hg).^2, 1);
        gainMM = mean(abs(Hg).^2 ./ (abs(Hg).^2 + 1/EsN0).^2, 1);
        noiseGainZF = [noiseGainZF, mean(gainZF)];
        noiseGainMM = [noiseGainMM, mean(gainMM)];   % norm-фактор усреднения

        % Для графиков на средней точке (первая реализация).
        if r == 1 && s == idxPlot
            HtruePlot = H(:,1);
            HlinN   = Hlin;  HdftN = Hdft;
            Xid = equalize_zf(Y(dataIdx,:), Htrue(dataIdx,:)); symsSax.ideal = Xid(:);
            Xli = equalize_zf(Y(dataIdx,:), HlinN(dataIdx,:)); symsSax.lin   = Xli(:);
            Xdf = equalize_zf(Y(dataIdx,:), HdftN(dataIdx,:)); symsSax.dft   = Xdf(:);
        end
    end

    % Посуммируем NMSE hist по последней реализации для гистограммы:
    nmseHist = [nmseHist; calc_nmse(H(dataIdx,:), Hlin(dataIdx,:), omegaMask), ...
                          calc_nmse(H(dataIdx,:), Hdft(dataIdx,:), omegaMask)];
end

% ---------------------------------------------------------------------
% 3. Итоговые метрики
% ---------------------------------------------------------------------
berIdeal = accIdeal(1,:) ./ accIdeal(2,:);
berLin   = accLin(1,:)   ./ accLin(2,:);
berDft   = accDft(1,:)   ./ accDft(2,:);
nmseLin  = nmseLin / numReal;
nmseDft  = nmseDft / numReal;

fprintf('Этап 1: N=%d, Ncp=%d, M=%d, пилотов=%d, реализаций=%d, экв=%s\n', ...
    N, Ncp, M, numPilots, numReal, ternary(cfg.useMMSE,'MMSE','ZF'));
fprintf('  Es/N0 | NMSE(lin)  | NMSE(dft)  | BER(ideal) | BER(lin)  | BER(dft)\n');
for s = 1:nPts
    fprintf(' %5.1f | %9.2e | %9.2e | %9.3e | %9.3e | %9.3e\n', ...
        snrDb(s), nmseLin(s), nmseDft(s), berIdeal(s), berLin(s), berDft(s));
end

% ---------------------------------------------------------------------
% 4. Визуализация
% ---------------------------------------------------------------------
% 4.1 Характеристики канала.
figure('Name', 'Этап 1: канал');
subplot(2,1,1); stem(abs(HtruePlot), 'b', 'Marker','.'); grid on;
xlabel('поднесущая'); ylabel('|H|'); title('АЧХ канала (1 символ)');
subplot(2,1,2); stem(angle(HtruePlot)*180/pi, 'b','Marker','.'); grid on;
xlabel('поднесущая'); ylabel('фаза, град'); title('ФЧХ канала');

% 4.2 NMSE от SNR.
figure('Name', 'Этап 1: NMSE');
semilogy(snrDb, nmseLin, 'b-o', snrDb, nmseDft, 'r-s'); grid on;
xlabel('Es/N0, дБ'); ylabel('NMSE'); title('NMSE оценки канала');
legend('LS+linear', 'LS+linear+DFT', 'Location','southwest');

% 4.3 Водопад BER с эталоном AWGN.
berAwgn = ber_theory(snrDb, M);
figure('Name', 'Этап 1: BER');
semilogy(snrDb, berAwgn, 'k--', 'LineWidth',1.2); hold on;
semilogy(snrDb, berIdeal, 'k-', 'LineWidth',1.8);
semilogy(snrDb, berLin, 'b-o', snrDb, berDft, 'r-s'); grid on;
xlabel('Es/N0, дБ'); ylabel('BER'); title('BER в многолучевом канале');
legend(awgn_label(M),'истинный канал','LS+linear','LS+linear+DFT','Location','southwest');

% 4.4 Созвездия оценщиков.
figure('Name', 'Этап 1: созвездия');
subplot(1,3,1); plot(real(symsSax.ideal(1:2000)), imag(symsSax.ideal(1:2000)), 'b.'); axis equal; grid on; title('истинный H');
subplot(1,3,2); plot(real(symsSax.lin(1:2000)),   imag(symsSax.lin(1:2000)),   'b.'); axis equal; grid on; title('LS+linear');
subplot(1,3,3); plot(real(symsSax.dft(1:2000)),   imag(symsSax.dft(1:2000)),   'b.'); axis equal; grid on; title('LS+linear+DFT');

% 4.5 Гистограмма NMSE по реализациям.
if ~isempty(nmseHist)
    figure('Name', 'Этап 1: гистограмма NMSE');
    histogram(nmseHist(:,1), 20); hold on; histogram(nmseHist(:,2), 20);
    xlabel('NMSE'); ylabel('частота'); title('Распределение NMSE по реализациям');
    legend('LS+linear','LS+linear+DFT','Location','northeast');
end

% 4.6 Шумовое усиление эквалайзера.
if ~isempty(noiseGainZF)
    figure('Name', 'Этап 1: шумовое усиление эквалайзера');
    semilogy(mean(reshape(noiseGainZF, nPts,[]), 2), 'b-o'); hold on;
    semilogy(mean(reshape(noiseGainMM, nPts,[]), 2), 'g-s');
    grid on; xlabel('точка SNR'); ylabel('шумовое усиление (средн. по тонам)');
    set(gca,'XTick',1:nPts,'XTickLabel',snrDb);
    title('Шумовое усиление эквалайзера ZF/MMSE');
    legend('ZF','MMSE','Location','northeast');
end

end

function v = ternary(c, a, b)
if c, v = a; else, v = b; end
end