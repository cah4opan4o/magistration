function run_stage3(varargin)
%RUN_STAGE3  Этап 3: интерполяция comb-типа в оценке канала OFDM.
%
%   run_stage3() использует параметры cfg_default.
%   run_stage3('M', 16, 'numReal', 5, 'tauRms', 1.5, 'numPilots', 16, ...).
%
%   Сравнение интерполяторов LS-оценок канала на равномерных comb-пилотах
%   (набор методов Этапа 3):
%       linear   - линейная            (дайджест (17), К9 (18))
%       quad     - квадратичная        (дайджест (35), К9 (18–19))
%       spline   - кубический сплайн   (К7 P6.3, дайджест (37), К7, программа 6.3)
%       dft      - DFT (sinc)          (К9 ур.(38))
%       fir      - низкочастотный FIR  (дайджест (36), К9 §V)
%   В качестве эталонов: истинный канал (известная H) и AWGN-теория.
%
%   Канал: непрерывный экспоненциальный PDP (continuousDelay), как на Этапе 2.
%   Пилоты равномерные: pilotIdx = 1:(N/numPilots):N (numPilots делит N),
%   что согласовано с DFT/FIR-интерполяторами.
%
%   Вывод:
%     - кривые NMSE(Es/N0) и BER(Es/N0) всех интерполяторов,
%     - АЧХ интерполяций одного символа (визуально: linear vs spline vs dft),
%     - созвездия на средней точке SNR,
%     - гистограмма NMSE по реализациям.
%
%   Источники:
%     [К7] Cho et al. (LS, сплайн, эквалайзеры).
%     [К9] Coleri et al. (linear, quad, FIR, DFT интерполяции).
%
%   Пример:
%     run_stage3('tauRms', 1, 'numPilots', 16);

% ---------------------------------------------------------------------
% 1. Параметры
% ---------------------------------------------------------------------
cfg = cfg_default();
for i = 1:2:length(varargin)
    cfg.(varargin{i}) = varargin{i+1};
end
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

% Канал для Этапа 3: непрерывный эксп. PDP, согласованный с ковариацией.
if ~isfield(cfg, 'continuousDelay') || isempty(cfg.continuousDelay)
    cfg.continuousDelay = true;
end
tauRms = delay_samples(cfg);

% Равномерные пилоты (шаг L), numPilots делит N.
if mod(N, numPilots) ~= 0
    error('RUN_STAGE3: numPilots=%d должен делить N=%d.', numPilots, N);
end
pilotIdx = comb_indices(N,numPilots);
Xp       = ones(numPilots, 1);
dataIdx  = setdiff(1:N, pilotIdx);
nDataBitPerSym = numel(dataIdx) * k;

% Длина FIR (по умолчанию 2*L+1 ≈ 2*шаг+1).
Lfir = 2*(N/numPilots) + 1;

% Имена методов (порядок важен для графиков).
methods = {'linear','quad','spline','dft','fir'};

% ---------------------------------------------------------------------
% 2. Накопители
% ---------------------------------------------------------------------
nPts = numel(snrDb);
nMet = numel(methods);
acc     = zeros(nMet, 2, nPts);    % [error; total] по методу и SNR
nmseAll = zeros(nMet, nPts);
nmseHist = [];
idxPlot  = ceil(nPts/3);
symsSax  = cell(nMet, 1);
HtruePlot = [];

% ---------------------------------------------------------------------
% 3. Цикл по реализациям и SNR
% ---------------------------------------------------------------------
for r = 1:numReal
    H = channel_gen_fading(cfg);          % N x nSymbols

    for s = 1:nPts
        EsN0 = 10^(snrDb(s)/10);

        bTx   = randi([0 1], nDataBitPerSym, nSymbols);
        Xdata = zeros(N, nSymbols);
        Xdata(dataIdx, :) = mod_map(bTx, M);
        [X, pIdxUsed, Xp] = pilot_insert(Xdata, numPilots, M, pilotIdx);

        xCp = ofdm_modulate(X, Ncp);
        yCp = channel_multipath(xCp, H, N, Ncp);
        w   = (randn(size(yCp)) + 1j*randn(size(yCp))) * sqrt(1/(2*EsN0));
        Y   = ofdm_demodulate(yCp + w, Ncp, N);

        Htrue = H;
        Hp    = est_ls_pilot(Y, Xp, pIdxUsed);      % LS на пилотах (факт.)
        omegaMask = true(numel(dataIdx), 1);

        for m = 1:nMet
            Hest = doInterp(methods{m}, Hp, pilotIdx, N, Lfir);
            nmseAll(m, s) = nmseAll(m, s) + calc_nmse(Htrue(dataIdx,:), Hest(dataIdx,:), omegaMask);

            % Демодуляция.
            if cfg.useMMSE
                Xhat = equalize_mmse(Y(dataIdx,:), Hest(dataIdx,:), 1/EsN0);
            else
                Xhat = equalize_zf(Y(dataIdx,:), Hest(dataIdx,:));
            end
            bRx  = demod_map(Xhat, M);
            [~, ne, nb] = calc_ber(bTx, bRx);
            acc(m,1,s) = acc(m,1,s) + ne;
            acc(m,2,s) = acc(m,2,s) + nb;
        end

        % Снимки для графиков (первая реализация, средняя точка SNR).
        if r == 1 && s == idxPlot
            HtruePlot = H(:,1);
            for m = 1:nMet
                He = doInterp(methods{m}, Hp, pilotIdx, N, Lfir);
                Xe = equalize_zf(Y(dataIdx,:), He(dataIdx,:));
                symsSax{m} = Xe(:);
            end
        end
    end

    % Гистограмма NMSE (последняя реализация).
    if r == numReal
        row = [];
        for m = 1:nMet
            He = doInterp(methods{m}, Hp, pilotIdx, N, Lfir);
            row = [row, calc_nmse(Htrue(dataIdx,:), He(dataIdx,:), omegaMask)];
        end
        nmseHist = row;
    end
end

% ---------------------------------------------------------------------
% 4. Усреднение и таблица
% ---------------------------------------------------------------------
berAll  = squeeze(acc(:,1,:)) ./ max(squeeze(acc(:,2,:)), 1);
nmseAll = nmseAll / numReal;

fprintf('Этап 3: N=%d, Ncp=%d, M=%d, пилотов=%d, реализаций=%d, tauRms=%.2f\n', ...
    N, Ncp, M, numPilots, numReal, tauRms);
fprintf('  Es/N0 |  NMSE(lin)|  NMSE(quad)| NMSE(spline)| NMSE(dft) |  NMSE(fir)\n');
for s = 1:nPts
    fprintf(' %5.1f | %9.2e | %9.2e | %9.2e | %9.2e | %9.2e\n', snrDb(s), ...
        nmseAll(1,s), nmseAll(2,s), nmseAll(3,s), nmseAll(4,s), nmseAll(5,s));
end
fprintf('  Es/N0 |  BER(lin) |  BER(quad) | BER(spline) |  BER(dft) |  BER(fir)\n');
for s = 1:nPts
    fprintf(' %5.1f | %9.3e | %9.3e | %9.3e | %9.3e | %9.3e\n', snrDb(s), ...
        berAll(1,s), berAll(2,s), berAll(3,s), berAll(4,s), berAll(5,s));
end

% ---------------------------------------------------------------------
% 5. Визуализация
% ---------------------------------------------------------------------
col = {'b','g','r','m','k'};
mk  = {'o','s','^','d','v'};

% 5.1 NMSE.
figure('Name', 'Этап 3: NMSE интерполяторы');
for m = 1:nMet
    semilogy(snrDb, nmseAll(m,:), [col{m} '-' mk{m}], 'LineWidth', 1.2); hold on;
end
grid on; xlabel('Es/N0, дБ'); ylabel('NMSE'); title('NMSE интерполяторов (Этап 3)');
legend(methods, 'Location', 'southwest');

% 5.2 BER водопад.
berAwgn = ber_theory(snrDb, M);
figure('Name', 'Этап 3: BER интерполяторы');
semilogy(snrDb, berAwgn, 'k--', 'LineWidth', 1.2); hold on;
for m = 1:nMet
    semilogy(snrDb, berAll(m,:), [col{m} '-' mk{m}], 'LineWidth', 1.2); hold on;
end
grid on; xlabel('Es/N0, дБ'); ylabel('BER'); title('BER интерполяторов (Этап 3)');
legend([{awgn_label(M)}, methods], 'Location', 'southwest');

% 5.3 Сравнение АЧХ на одном символе (linear vs spline vs dft vs fir).
HeHist = cell(nMet,1);
for m = 1:nMet
    HeHist{m} = doInterp(methods{m}, Hp, pilotIdx, N, Lfir);
end
figure('Name', 'Этап 3: АЧХ интерполяций');
subplot(2,1,1); grid on; hold on;
stem(pilotIdx, abs(Htrue(pilotIdx,1)), 'k', 'Marker','d'); 
plot(1:N, abs(Htrue(:,1)), 'k-', 'LineWidth',1.5, 'DisplayName','истинный');
for m=1:nMet, plot(1:N, abs(HeHist{m}(:,1)), [col{m} '--'], 'DisplayName',methods{m}); end
xlabel('поднесущая'); ylabel('|H|'); title('АЧХ (1 символ)'); legend('Location','best');
subplot(2,1,2); grid on; hold on;
stem(pilotIdx, angle(Htrue(pilotIdx,1))*180/pi, 'k', 'Marker','d');
plot(1:N, angle(Htrue(:,1))*180/pi, 'k-', 'LineWidth',1.5);
for m=1:nMet, plot(1:N, angle(HeHist{m}(:,1))*180/pi, [col{m} '--']); end
xlabel('поднесущая'); ylabel('фаза, град'); title('ФЧХ (1 символ)');

% 5.4 Созвездия.
figure('Name', 'Этап 3: созвездия');
for m = 1:nMet
    subplot(2, ceil(nMet/2), m);
    plot(real(symsSax{m}(1:2000)), imag(symsSax{m}(1:2000)), '.'); axis equal; grid on;
    title(methods{m});
end

% 5.5 Гистограмма NMSE.
if ~isempty(nmseHist)
    figure('Name', 'Этап 3: гистограмма NMSE');
    for m = 1:nMet
        histogram(nmseHist(m), 'FaceColor', col{m}); hold on;
    end
    xlabel('NMSE (послед. реализация)'); ylabel('частота'); grid on;
    title('NMSE по методам'); legend(methods, 'Location','northeast');
end

end

function Hfull = doInterp(method, Hp, pilotIdx, N, Lfir)
%DOINTERP  Вызов интерполятора по имени метода (вспомогательная).
switch method
    case 'fir'
        Hfull = feval(['interp_' method], Hp, pilotIdx, N, Lfir, 'hann');
    otherwise
        Hfull = feval(['interp_' method], Hp, pilotIdx, N, 'hold');
end
end