function run_baseline_awgn(varargin)
%RUN_BASELINE_AWGN  Этап 0: базовая AWGN-модель с идеальным каналом.
%
%   run_baseline_awgn() использует параметры по умолчанию (cfg_default).
%   run_baseline_awgn('M', 16, 'N', 256) переопределяет отдельные поля.
%
%   Цель:
%     Калибровка конвейера модуляции/демодуляции OFDM в канале AWGN при
%     известном (идеальном) канале. Строится сравнение смоделированной BER
%     и теоретической кривой ber_theory для BPSK/QPSK/16-QAM. Совпадение
%     подтверждает корректность унитарных DFT/IDFT и связь SNR.
%
%   Математическая модель (см. диджест, ур.(1)-(6)):
%     xCP = IDFT(X) + CP          (унитарное, 1/sqrt(N))
%     y   = x + w,  w ~ CN(0, sigma2)
%     Y   = DFT(y)                (унитарное, 1/sqrt(N))
%     При единичной мощности |X|^2=1 унитарное преобразование сохраняет
%     мощность, поэтому SNR на поднесущую Es/N0 = 1/sigma2. Шум в частотной
%     области имеет дисперсию sigma2 (белый шум).
%
%   Связь SNR:
%     Для заданного Es/N0 (дБ) дисперсия шума во временной и частотной
%     областях sigma2 = 10^(-EsN0_db/10). CP-накладные расходы не учитываются
%     в базаовой калибровке (SNR отнесено к полезной части символа).
%
%   Выходные данные:
%     - график BER от Es/N0 для M=QPSK (или заданного) против теории.
%     - созвездие после идеального эквалайзера на средней точке SNR.
%
%   Источники:
%     [К1] van de Beek (унитарная DFT-модель, ур.(1)-(6)).
%     [К7] Cho et al. (модуль абсолют/демодуляции в AWGN, гл.6).
%     [К9] Coleri et al. (block-структура).

% ---------------------------------------------------------------------
% 1. Параметры
% ---------------------------------------------------------------------
cfg = cfg_default();
for i = 1:2:length(varargin)
    cfg.(varargin{i}) = varargin{i+1};
end

N        = cfg.N;
Ncp      = cfg.Ncp;
M        = cfg.M;
nSymbols = cfg.nSymbols;
snrDb    = cfg.snrDbGrid;
k        = log2(M);
nBitsPerSym = N * k;              % бит в одном OFDM-символе (все поднесущие данные)

% ---------------------------------------------------------------------
% 2. Прогон по SNR
% ---------------------------------------------------------------------
if ~isfield(cfg,'seed'), cfg.seed=0; end
rng(cfg.seed);
counts = zeros(numel(snrDb),2);
berSim  = zeros(size(snrDb));
berRef  = ber_theory(snrDb, M);

% Точка SNR для демонстрационного созвездия (средняя).
idxPlot   = ceil(numel(snrDb) / 2);
snrPlotDb = snrDb(idxPlot);
symsPlot  = [];

for s = 1:numel(snrDb)
    EsN0   = 10^(snrDb(s)/10);
    sigma2 = 1 / EsN0;            % дисперсия шума (мощность символа = 1)

    nErr = 0; nTot = 0;

    % Несколько реализаций для статистики ошибок на низких SNR.
    for r = 1:max(1, 4)
        % --- Биты и символы ---
        bTx   = randi([0 1], N*k, nSymbols);  % (k*N) x nSymbols
        X     = mod_map(bTx, M);              % N x nSymbols, единичная мощность

        % --- Передача (IDFT+CP), канал (AWGN), приём (снятие CP+DFT) ---
        xCp   = ofdm_modulate(X, Ncp);
        w     = (randn(size(xCp)) + 1j*randn(size(xCp))) * sqrt(sigma2/2);
        yCp   = xCp + w;
        Y     = ofdm_demodulate(yCp, Ncp, N);

        % --- Эквалайзер при идеальном канале H=1 (Этап 0) ---
        Hest  = ones(N, 1);
        if cfg.useMMSE
            xe = equalize_mmse(Y, Hest, sigma2)*(1+sigma2); % единичное усиление перед решением QAM
        else
            xe = equalize_zf(Y, Hest);
        end

        % --- Демодуляция и BER ---
        bRx  = demod_map(xe, M);
        [~, ne, nt] = calc_ber(bTx, bRx);
        nErr = nErr + ne; nTot = nTot + nt;

        if s == idxPlot
            symsPlot = [symsPlot; xe(:)];   % накопление для созвездия
        end
    end

    berSim(s) = nErr / nTot;
    counts(s,:) = [nErr nTot];
end

% ---------------------------------------------------------------------
% 3. Визуализация
% ---------------------------------------------------------------------
figure('Name', 'Этап 0: калибровка BER в AWGN');
semilogy(snrDb, berRef, 'k-', 'LineWidth', 1.5); hold on;
semilogy(snrDb, berSim, 'ro-', 'LineWidth', 1.2, 'MarkerSize', 5);
grid on;
xlabel('Es/N0, дБ'); ylabel('BER');
title(sprintf('Калибровка AWGN, M=%d', M));
legend(awgn_label(M), 'симуляция', 'Location', 'southwest');

% Созвездие после идеального эквалайзера.
plot_constellation(symsPlot, M, sprintf('Созвездие на Es/N0=%.0f дБ', snrPlotDb));

fprintf('M=%d, N=%d, Ncp=%d\n', M, N, Ncp);
fprintf('  Es/N0 [дБ]    BER (sim)    BER (AWGN)   ошибки / биты\n');
for s = 1:numel(snrDb)
    fprintf('  %6.1f     %10.3e   %10.3e  %d / %d', snrDb(s), berSim(s), berRef(s),counts(s,:));
    if counts(s,1)==0
        fprintf('  верхняя 95%% граница (независимые биты): %.3g',-expm1(log(0.05)/counts(s,2)));
    end
    fprintf('\n');
end

end