function run_stage4(varargin)
%RUN_STAGE4  Этап 4: 2D-Wiener и каскадная 2x1D оценка канала OFDM.
%
%   run_stage4() использует параметры cfg_default.
%   run_stage4('M', 16, 'numReal', 5, 'tauRms', 1.5, 'numPilots', 16, ...
%              'fDnorm', 0.05, 'winTime', 2, ...).
%
%   Сравнение методов оценки канала Этапа 4 (частотно-временная обработка):
%       linear     - LS на пилотах + линейная интерполяция по частоте [К9]
%       dft        - LS на пилотах + DFT/sinc интерполяция по частоте     [К9]
%       lmmse1d    - полный частотный 1D-LMMSE (без временной фильтрации) [К2/К7]
%       wiener2d   - полный 2D-Wiener фильтр (время+частота)              [К8]
%       cascade2x1d- каскадная 2x1D: частотный 1D-LMMSE затем временной
%                    1D-Wiener                                            [К8 ур.(46)]
%
%   Канал: Jakes по времени (r_t=J0, [К3/К7]) + непрерывный эксп. PDP по
%   частоте (r_f, [К7 ур.(18)]), continuousDelay=true. Пилоты равномерные
%   comb (pilotIdx=1:L:N), numPilots делит N.
%
%   Метрики: NMSE(Es/N0) и BER(Es/N0) по data-поднесущим, + снимки созвездий
%   и разрез МСЕ по времени (иллюстрация эффекта временного сглаживания).
%
%   Источники:
%     [К8] Hoeher, Kaiser, Robertson. Two-Dimensional Pilot-Symbol-Aided
%          Channel Estimation by Wiener Filtering.
%     [К2] Edfors et al. (LMMSE), [К3] Li-Cimini (Jakes r_t),
%     [К7] Cho et al. (LMMSE, эксп. PDP), [К9] Coleri et al. (interp).
%
%   Пример:
%     run_stage4('winTime', 2, 'fDnorm', 0.05, 'numPilots', 8);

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

% Нормированный допплер и RMS-задержка (в нормированной системе).
fDnorm = 0.05;
if isfield(cfg, 'fDnorm'), fDnorm = cfg.fDnorm; end
if fDnorm >= 0.5
    error('RUN_STAGE4: fDnorm=%g >= 0.5 нарушает условие выборки по времени.', fDnorm);
end

tauRms = 1;
if isfield(cfg, 'tauRms'), tauRms = cfg.tauRms; end

winTime = 2;
if isfield(cfg, 'winTime'), winTime = cfg.winTime; end

% continuum: непрерывный эксп. PDP (согласован с ковариацией LMMSE).
if ~isfield(cfg, 'continuousDelay') || isempty(cfg.continuousDelay)
    cfg.continuousDelay = true;
end
cfg.fDnorm = fDnorm;

% Равномерные пилоты (шаг L), numPilots делит N.
if mod(N, numPilots) ~= 0
    error('RUN_STAGE4: numPilots=%d должен делить N=%d.', numPilots, N);
end
pilotIdx = 1 : (N/numPilots) : N;
Xp       = ones(numPilots, 1);
dataIdx  = setdiff(1:N, pilotIdx);
nDataBitPerSym = numel(dataIdx) * k;
tauRmsNorm = tauRms / N;

% Константа созвездия beta (К2 ур.(21)): QPSK/BPSK=1, 16-QAM=17/9.
switch M
    case 2,  beta = 1;
    case 4,  beta = 1;
    case 16, beta = 17/9;
    otherwise, beta = 1;
end

% Имена методов.
methods = {'linear','dft','lmmse1d','wiener2d','cascade2x1d'};
nMet = numel(methods);

% ---------------------------------------------------------------------
% 2. Накопители
% ---------------------------------------------------------------------
nPts        = numel(snrDb);
acc         = zeros(nMet, 2, nPts);   % [error; total] биты
nmseAll     = zeros(nMet, nPts);
idxPlot     = ceil(nPts/2);
symsCell    = cell(nMet, 1);
msetTime    = zeros(nMet, nSymbols);  % NMSE по времени (первая реализация)
HtrueCache  = [];

% ---------------------------------------------------------------------
% 3. Цикл по реализациям и SNR
% ---------------------------------------------------------------------
for r = 1:numReal
    H = channel_gen_fading(cfg);       % N x nSymbols, Jakes+эксп.PDP
    msetTime = zeros(nMet, nSymbols);  % сброс временного профиля

    for s = 1:nPts
        EsN0 = 10^(snrDb(s)/10);

        bTx    = randi([0 1], nDataBitPerSym, nSymbols);
        Xdata  = zeros(N, nSymbols);
        Xdata(dataIdx, :) = mod_map(bTx, M);
        [X, pIdxUsed, Xp] = pilot_insert(Xdata, numPilots, M, pilotIdx);

        xCp = ofdm_modulate(X, Ncp);
        yCp = channel_multipath(xCp, H, N, Ncp);
        w   = (randn(size(yCp)) + 1j*randn(size(yCp))) * sqrt(1/(2*EsN0));
        Y   = ofdm_demodulate(yCp + w, Ncp, N);

        Htrue  = H;
        Hp     = est_ls_pilot(Y, Xp, pIdxUsed);   % numPilots x nSymbols

        % Оценки Этапа 4.
        for m = 1:nMet
            Hest = doEst(methods{m}, Hp, pilotIdx, N, numPilots, ...
                          fDnorm, tauRmsNorm, EsN0, beta, winTime);
            nmseAll(m,s) = nmseAll(m,s) + calc_nmse(Htrue(dataIdx,:), Hest(dataIdx,:));

            % BER.
            if cfg.useMMSE
                Xhat = equalize_mmse(Y(dataIdx,:), Hest(dataIdx,:), 1/EsN0);
            else
                Xhat = equalize_zf(Y(dataIdx,:), Hest(dataIdx,:));
            end
            bRx = demod_map(Xhat, M);
            [~, ne, nb] = calc_ber(bTx, bRx);
            acc(m,1,s) = acc(m,1,s) + ne;
            acc(m,2,s) = acc(m,2,s) + nb;

            % Временной профиль NMSE (последняя реализация, средн. SNR).
            if r == numReal && s == idxPlot
                eT = abs(Hest(dataIdx,:) - Htrue(dataIdx,:)).^2;      % nD x Lsym
                dT = sum(abs(Htrue(dataIdx,:)).^2, 1);                % 1 x Lsym
                msetTime(m,:) = sum(eT, 1) ./ max(dT, eps);
            end

            % Созвездия (первая реализация, средн. SNR).
            if r == 1 && s == idxPlot
                Xe = equalize_zf(Y(dataIdx,:), Hest(dataIdx,:));
                symsCell{m} = Xe(:);
            end
        end
    end
end

% ---------------------------------------------------------------------
% 4. Усреднение и таблица
% ---------------------------------------------------------------------
berAll  = squeeze(acc(:,1,:)) ./ max(squeeze(acc(:,2,:)), 1);
nmseAll = nmseAll / numReal;

fprintf('Этап 4: N=%d, Ncp=%d, M=%d, пилотов=%d, реализаций=%d, tauRms=%.2f, fDnorm=%.3f, winTime=%d\n', ...
    N, Ncp, M, numPilots, numReal, tauRms, fDnorm, winTime);
fprintf('  Es/N0 | NMSE(lin) | NMSE(dft) | NMSE(1d) | NMSE(2dW) | NMSE(casc)\n');
for s = 1:nPts
    fprintf(' %5.1f | %9.2e | %9.2e | %9.2e | %9.2e | %9.2e\n', snrDb(s), ...
        nmseAll(1,s), nmseAll(2,s), nmseAll(3,s), nmseAll(4,s), nmseAll(5,s));
end
fprintf('  Es/N0 | BER(lin) | BER(dft) | BER(1d) | BER(2dW) | BER(casc)\n');
for s = 1:nPts
    fprintf(' %5.1f | %9.3e | %9.3e | %9.3e | %9.3e | %9.3e\n', snrDb(s), ...
        berAll(1,s), berAll(2,s), berAll(3,s), berAll(4,s), berAll(5,s));
end

% ---------------------------------------------------------------------
% 5. Визуализация
% ---------------------------------------------------------------------
col = {'b','g','r','m','c'};
mk  = {'o','s','^','d','v'};

% 5.1 NMSE.
figure('Name', 'Этап 4: NMSE методов');
for m = 1:nMet
    semilogy(snrDb, nmseAll(m,:), [col{m} '-' mk{m}], 'LineWidth', 1.2); hold on;
end
grid on; xlabel('Es/N0, дБ'); ylabel('NMSE');
title(sprintf('NMSE (Этап 4, fDnorm=%.3f)', fDnorm));
legend(methods, 'Location', 'southwest');

% 5.2 BER.
berAwgn = ber_theory(snrDb, M);
figure('Name', 'Этап 4: BER методов');
semilogy(snrDb, berAwgn, 'k--', 'LineWidth', 1.2); hold on;
for m = 1:nMet
    semilogy(snrDb, berAll(m,:), [col{m} '-' mk{m}], 'LineWidth', 1.2); hold on;
end
grid on; xlabel('Es/N0, дБ'); ylabel('BER');
legend([{'AWGN (теор.)'}, methods], 'Location', 'southwest');

% 5.3 Временной профиль NMSE (подв.: 2D-Wiener сглаживает по времени).
if nSymbols > 30
    figure('Name', 'Этап 4: NMSE по времени');
    tAxis = 1:nSymbols;
    plot(tAxis, 10*log10(msetTime.'), 'LineWidth', 1.1); grid on;
    xlabel('номер OFDM-символа'); ylabel('NMSE, дБ');
    title('Профиль NMSE по времени (средн. SNR)');
    legend(methods, 'Location', 'best');
end

% 5.4 Созвездия.
figure('Name', 'Этап 4: созвездия');
for m = 1:nMet
    subplot(2, ceil(nMet/2), m);
    plot(real(symsCell{m}(1:3000)), imag(symsCell{m}(1:3000)), '.'); axis equal; grid on;
    title(methods{m});
end

end

% ---------------------------------------------------------------------
% Вспомогательная: диспетчер методов Этапа 4
% ---------------------------------------------------------------------
function Hest = doEst(method, Hp, pilotIdx, N, numPilots, fDnorm, tauRmsNorm, EsN0, beta, winTime)
switch method
    case 'linear'
        Hest = interp_linear(Hp, pilotIdx, N, 'hold');
    case 'dft'
        Hest = interp_dft(Hp, pilotIdx, N, 'hold');
    case 'lmmse1d'
        Hest = est_lmmse(Hp, pilotIdx, (1:N).', tauRmsNorm, EsN0, beta);
    case 'wiener2d'
        Hest = est_2d_wiener(Hp, pilotIdx, fDnorm, tauRmsNorm, EsN0, ...
                             'targetIdx', (1:N).', 'winTime', winTime);
    case 'cascade2x1d'
        Hest = est_cascade_2x1d(Hp, pilotIdx, fDnorm, tauRmsNorm, EsN0, beta, ...
                                'targetIdx', (1:N).', 'winTime', winTime);
    otherwise
        error('RUN_STAGE4: неизвестный метод %s.', method);
end
end