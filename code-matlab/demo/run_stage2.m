function run_stage2(varargin)
%RUN_STAGE2  Этап 2: LMMSE и SVD-LMMSE оценка канала в OFDM.
%
%   run_stage2() использует параметры cfg_default.
%   run_stage2('M', 16, 'numReal', 5, 'pdpType', 'exp', ...) переопределяет.
%
%   Сравнение оценщиков канала в многолучевом Rayleigh-канале
%   (непрерывный экспоненциальный PDP, согласованный с ковариацией LMMSE):
%     Пилотная (comb) схема, 12.5% пилотов:
%       - LS на пилотах + линейная интерполяция    (К9 ур.(17))  [Этап 1]
%       - LS + линейная + DFT-отсечение            (К7 ур.(33))  [Этап 1]
%       - comb-LMMSE (ковариационный вес на пилотах) (К7 P6.2,
%         К2 ур.(22)-(23))                                       [Этап 2]
%       - SVD-LMMSE на пилотах (pilot-only) + интерполяция
%         (К2 ур.(24)-(26), К4)                                  [Этап 2]
%     Полное обучение (эталонные элементы НИЖНЕЙ границы NMSE):
%       - full-LMMSE (все тоны)                    (К2 ур.(20)-(21))
%       - full-SVD-LMMSE (низкоранговая, все тоны) (К2 ур.(26)).
%
%   Канал: continuousDelay=true, экспоненциальный непрерывный PDP со
%   средним tauRms (в отсчётах), частотная корреляция соответствует
%   модели r_f[d] = (1+j*2*pi*tauRms*d*Delta_f)^{-1} (К7 ур.(18)),
%   поэтому статистика LMMSE согласована с реальным каналом.
%
%   Вывод:
%     - кривые NMSE(Es/N0) и BER(Es/N0) для comb-оценщиков (Этап 1 и 2),
%     - кривые NMSE(Es/N0) для full-LMMSE/full-SVD (нижняя граница),
%     - созвездия на средней точке SNR,
%     - гистограмма NMSE по реализациям,
%     - профиль NMSE по рангу p SVD-LMMSE (pilot-only).
%
%   Модель SNR: данные и пилоты единичной мощности |X|^2=1, Es/N0=1/sigma2.
%
%   Источники:
%     [К2] Edfors et al. (LMMSE, SVD).
%     [К4] Hsieh & Wei (pilot-only SVD).
%     [К7] Cho et al. (LS, интерполяция, DFT, LMMSE P6.2, эквалайзеры).
%     [К9] Coleri et al. (comb-LS, линейная интерполяция).
%
%   Пример:
%     run_stage2('svdRank', 4, 'M', 16);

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

% Согласованный канал для Этапа 2 (непрерывные задержки).
if ~isfield(cfg, 'continuousDelay') || isempty(cfg.continuousDelay)
    cfg.continuousDelay = true;
end
tauRms = 1;
if isfield(cfg, 'tauRms'), tauRms = cfg.tauRms; end
tauRmsNorm = tauRms / N;             % нормированная RMS задержка для LMMSE

% Пилотная схема (comb, 12.5%: проверка на охват).
pilotIdx = round(1 + (0:numPilots-1)* (N-1) / (numPilots-1));
Xp       = ones(numPilots, 1);
dataIdx  = setdiff(1:N, pilotIdx);
nDataBitPerSym = numel(dataIdx) * k;

% Ранг SVD (по умолч. 75% числа пилотов; подбирается в analyze_stage2).
if isfield(cfg, 'svdRank') && ~isempty(cfg.svdRank)
    svdRank = cfg.svdRank;
else
    svdRank = max(1, ceil(0.75 * numPilots));
end

% beta = E|X|^2 * E|X|^{-2}: для постоянного модуля (BPSK/QPSK) beta=1,
% для 16-QAM (амплитуды 1,3) beta=17/9 (К2 ур.(21)). Единичные пилоты
% |Xp|=1 дают beta_pilot=1.
switch M
    case {2, 4},    beta = 1;
    case 16,        beta = 17/9;
    otherwise,      beta = 1;
end

% Предвычисление ковариаций для LMMSE.
Rpp = channel_cov_freq(N, tauRmsNorm, 'idx', pilotIdx);       % пилот-пилот
R_HH = channel_cov_freq(N, tauRmsNorm);                        % полная R_HH

% ---------------------------------------------------------------------
% 2. Накопители
% ---------------------------------------------------------------------
nPts     = numel(snrDb);
accLin   = zeros(2, nPts);
accDft   = zeros(2, nPts);
accLm    = zeros(2, nPts);
accSvd   = zeros(2, nPts);
nmseLin  = zeros(1, nPts);
nmseDft  = zeros(1, nPts);
nmseLm   = zeros(1, nPts);
nmseSvd  = zeros(1, nPts);
nmseFull = zeros(1, nPts);
nmseSvdFull = zeros(1, nPts);
svdProfile = [];      % NMSE по рангу p (pilot-only), последняя реализация
nmseHist = [];

idxPlot = ceil(nPts/3);
symsSax = struct('ls', [], 'dft', [], 'lmmse', [], 'svd', []);

% ---------------------------------------------------------------------
% 3. Цикл по реализациям и SNR
% ---------------------------------------------------------------------
for r = 1:numReal
    H = channel_gen_fading(cfg);          % N x nSymbols (continuous)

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

        % --- Comb-оценщики --------------------------------------------
        Htrue = H;
        Hp    = est_ls_pilot(Y, Xp, pilotIdx);                  % LS на пилотах
        Hlin  = interp_linear(Hp, pilotIdx, N, 'hold');          % LS+linear
        Hdft  = est_dft_trunc(Hlin, Ncp);                        % +DFT-отсечение
        Hlm   = est_lmmse(Hp, pilotIdx, dataIdx, tauRmsNorm, EsN0, beta); % comb-LMMSE
        HsvP  = est_lmmse_svd(Hp, Rpp, svdRank, EsN0, beta);     % pilot-only SVD
        Hsv   = interp_linear(HsvP, pilotIdx, N, 'hold');        % SVD+interp

        % --- Full-эталон (NMSE, все тоны как известные refs) ---------
        % Используем истинные переданные символы X как опорные для LS.
        HlsFull = Y ./ X;                                        % N x Lsym
        Hfull   = est_lmmse(HlsFull, (1:N)', (1:N)', tauRmsNorm, EsN0, beta);
        HsvFull = est_lmmse_svd(HlsFull, R_HH, N, EsN0, beta);   % p=N ~ full

        % --- NMSE (по data-тонам) ------------------------------------
        omegaMask = true(numel(dataIdx), 1);
        nmseLin(1,s) = nmseLin(1,s) + calc_nmse(Htrue(dataIdx,:), Hlin(dataIdx,:), omegaMask);
        nmseDft(1,s) = nmseDft(1,s) + calc_nmse(Htrue(dataIdx,:), Hdft(dataIdx,:), omegaMask);
        nmseLm(1,s)  = nmseLm(1,s)  + calc_nmse(Htrue(dataIdx,:), Hlm, omegaMask);
        nmseSvd(1,s) = nmseSvd(1,s) + calc_nmse(Htrue(dataIdx,:), Hsv(dataIdx,:), omegaMask);
        nmseFull(1,s)    = nmseFull(1,s)    + calc_nmse(Htrue(dataIdx,:), Hfull(dataIdx,:), omegaMask);
        nmseSvdFull(1,s) = nmseSvdFull(1,s) + calc_nmse(Htrue(dataIdx,:), HsvFull(dataIdx,:), omegaMask);

        % --- BER: демодуляция с оценками ------------------------------
        for est = 1:4
            switch est
                case 1, Hest = Hlin;
                case 2, Hest = Hdft;
                case 3, Hest = zeros(N, nSymbols); Hest(dataIdx,:) = Hlm; Hest(pilotIdx,:)=H(pilotIdx,:);
                case 4, Hest = Hsv;
            end
            if cfg.useMMSE
                Xhat = equalize_mmse(Y(dataIdx,:), Hest(dataIdx,:), 1/EsN0);
            else
                Xhat = equalize_zf(Y(dataIdx,:), Hest(dataIdx,:));
            end
            bRx  = demod_map(Xhat, M);
            [~, ne, nb] = calc_ber(bTx, bRx);
            switch est
                case 1, accLin(:,s) = accLin(:,s) + [ne; nb];
                case 2, accDft(:,s) = accDft(:,s) + [ne; nb];
                case 3, accLm(:,s)  = accLm(:,s)  + [ne; nb];
                case 4, accSvd(:,s) = accSvd(:,s) + [ne; nb];
            end
        end

        % Профиль по рангу (pilot-only SVD) на последней реализации.
        if r == numReal
            for pr = 1:numPilots
                Hp_s = est_lmmse_svd(Hp, Rpp, pr, EsN0, 1);
                Hsv_s = interp_linear(Hp_s, pilotIdx, N, 'hold');
                svdProfile(s, pr) = calc_nmse(Htrue(dataIdx,:), Hsv_s(dataIdx,:), omegaMask);
            end
        end

        % Созвездия для графика (первая реализация, средняя точка SNR).
        if r == 1 && s == idxPlot
            HlmmF = zeros(N, nSymbols); HlmmF(dataIdx,:) = Hlm; HlmmF(pilotIdx,:)=Htrue(pilotIdx,:);
            Xls = equalize_zf(Y(dataIdx,:), Hlin(dataIdx,:)); symsSax.ls   = Xls(:);
            Xdf = equalize_zf(Y(dataIdx,:), Hdft(dataIdx,:)); symsSax.dft  = Xdf(:);
            Xlm = equalize_zf(Y(dataIdx,:), HlmmF(dataIdx,:)); symsSax.lmmse = Xlm(:);
            Xsv = equalize_zf(Y(dataIdx,:), Hsv(dataIdx,:));  symsSax.svd  = Xsv(:);
        end
    end

    % Гистограмма NMSE по последней реализации.
    if r == numReal
        nmseHist = [nmseHist; calc_nmse(Htrue(dataIdx,:), Hlin(dataIdx,:), omegaMask), ...
                              calc_nmse(Htrue(dataIdx,:), Hlm, omegaMask), ...
                              calc_nmse(Htrue(dataIdx,:), Hsv(dataIdx,:), omegaMask)];
    end
end

% ---------------------------------------------------------------------
% 4. Усреднение и вывод
% ---------------------------------------------------------------------
berLin   = accLin(1,:) ./ accLin(2,:);
berDft   = accDft(1,:) ./ accDft(2,:);
berLm    = accLm(1,:)  ./ accLm(2,:);
berSvd   = accSvd(1,:) ./ accSvd(2,:);
nmseLin  = nmseLin / numReal;
nmseDft  = nmseDft / numReal;
nmseLm   = nmseLm  / numReal;
nmseSvd  = nmseSvd / numReal;
nmseFull = nmseFull / numReal;
nmseSvdFull = nmseSvdFull / numReal;

fprintf('Этап 2: N=%d, Ncp=%d, M=%d, пилотов=%d, реализаций=%d, svdRank=%d\n', ...
    N, Ncp, M, numPilots, numReal, svdRank);
fprintf('  Es/N0 |  NMSE(LS)  |  NMSE(DFT) |  NMSE(LMMSE)| NMSE(SVD) | NMSE(fullLM) | NMSE(fullSVD)\n');
for s = 1:nPts
    fprintf(' %5.1f | %9.2e | %9.2e | %9.2e | %9.2e | %9.2e | %9.2e\n', ...
        snrDb(s), nmseLin(s), nmseDft(s), nmseLm(s), nmseSvd(s), nmseFull(s), nmseSvdFull(s));
end
fprintf('  Es/N0 |  BER(LS)   |  BER(DFT)  |  BER(LMMSE) | BER(SVD)\n');
for s = 1:nPts
    fprintf(' %5.1f | %9.3e | %9.3e | %9.3e | %9.3e\n', ...
        snrDb(s), berLin(s), berDft(s), berLm(s), berSvd(s));
end

% ---------------------------------------------------------------------
% 5. Визуализация
% ---------------------------------------------------------------------
% 5.1 NMSE comb-оценщиков.
figure('Name', 'Этап 2: NMSE comb');
semilogy(snrDb, nmseLin, 'b-o', snrDb, nmseDft, 'm-s', snrDb, nmseLm, 'r-^', ...
         snrDb, nmseSvd, 'g-d'); grid on;
xlabel('Es/N0, дБ'); ylabel('NMSE'); title('NMSE comb-оценщиков (Этап 2)');
legend('LS+linear','LS+linear+DFT','LMMSE (comb)','SVD-LMMSE (pilot)+lin','Location','southwest');

% 5.2 NMSE full-эталоны (нижняя граница).
figure('Name', 'Этап 2: NMSE full');
semilogy(snrDb, nmseLm, 'r-^', snrDb, nmseFull, 'k--', snrDb, nmseSvdFull, 'k-'); grid on;
xlabel('Es/N0, дБ'); ylabel('NMSE'); title('NMSE: comb-LMMSE против full-LMMSE/SVD');
legend('LMMSE (comb)','full-LMMSE','full-SVD-LMMSE','Location','southwest');
% Помечаем, что full использует идеальные опорные символы (нижняя граница).

% 5.3 BER водопад с AWGN-эталоном и истинным каналом.
berAwgn = ber_theory(snrDb, M);
figure('Name', 'Этап 2: BER');
semilogy(snrDb, berAwgn, 'k--', 'LineWidth', 1.1); hold on;
semilogy(snrDb, berLin, 'b-o', snrDb, berDft, 'm-s', snrDb, berLm, 'r-^', snrDb, berSvd, 'g-d'); grid on;
xlabel('Es/N0, дБ'); ylabel('BER'); title('BER в многолучевом канале (Этап 2)');
legend('AWGN (теор.)','LS+linear','LS+linear+DFT','LMMSE (comb)','SVD-LMMSE (pilot)','Location','southwest');

% 5.4 Созвездия.
figure('Name', 'Этап 2: созвездия');
subplot(2,2,1); plot(real(symsSax.ls(1:2000)), imag(symsSax.ls(1:2000)), 'b.'); axis equal; grid on; title('LS+linear');
subplot(2,2,2); plot(real(symsSax.dft(1:2000)), imag(symsSax.dft(1:2000)), 'b.'); axis equal; grid on; title('LS+linear+DFT');
subplot(2,2,3); plot(real(symsSax.lmmse(1:2000)), imag(symsSax.lmmse(1:2000)), 'b.'); axis equal; grid on; title('LMMSE (comb)');
subplot(2,2,4); plot(real(symsSax.svd(1:2000)), imag(symsSax.svd(1:2000)), 'b.'); axis equal; grid on; title('SVD-LMMSE (pilot)');

% 5.5 Гистограмма NMSE.
if ~isempty(nmseHist)
    figure('Name', 'Этап 2: гистограмма NMSE');
    histogram(nmseHist(:,1), 20); hold on;
    histogram(nmseHist(:,2), 20); histogram(nmseHist(:,3), 20);
    xlabel('NMSE'); ylabel('частота'); title('Распределение NMSE по реализациям');
    legend('LS+linear','LMMSE (comb)','SVD-LMMSE (pilot)','Location','northeast');
end

% 5.6 Профиль NMSE по рангу SVD (pilot-only).
if size(svdProfile, 1) > 0
    figure('Name', 'Этап 2: профиль ранга SVD');
    h = plot(1:numPilots, svdProfile(idxPlot, :), 'g-o'); grid on;
    xlabel('ранг p'); ylabel('NMSE'); title('NMSE pilot-only SVD-LMMSE от ранга (средн. точка SNR)');
    hold on;
    [~, bp] = min(svdProfile(idxPlot, :));
    hLine = plot(bp, svdProfile(idxPlot, bp), 'ro', 'MarkerSize', 8); grid on;
    legend([h hLine], 'NMSE(p)', sprintf('opt p=%d', bp), 'Location','northeast');
end

end