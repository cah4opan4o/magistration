function analyze_stage2(varargin)
%ANALYZE_STAGE2  Исследования для Этапа 2: LMMSE и SVD-LMMSE.
%
%   analyze_stage2() использует параметры cfg_default (и размер прогонов,
%   достаточный для стабильных NMSE).
%   analyze_stage2('numReal', 6, 'nSymbols', 1500, ...) переопределяет.
%
%   Исследования:
%     A. Профиль NMSE по рангу p SVD-LMMSE (pilot-only) при нескольких SNR.
%        Показывает выбор порядка p (К2 ур.(26)); при p->D переходит в
%        полный LMMSE.
%     B. Влияние числа пилотов (numPilots): NMSE(SNR) для LS+linear и
%        comb-LMMSE при numPilots = {8, 16}.
%     C. Влияние частотной селективности (tauRms): NMSE(SNR) при
%        tauRms = {1, 2, 4} - в каком режиме LMMSE даёт максимум выигрыша.
%     D. Согласованность модели: эмпирическая ковариация канала (усреднённая
%        по символам) против модельной r_f[k]=(1+j*2*pi*tauRms*d/N)^{-1}
%        (К7 ур.(18)).
%
%   Вывод: таблицы NMSE и графики-исследования.
%
%   Источники:
%     [К2] Edfors et al. (LMMSE и SVD).
%     [К7] Cho et al. (LS, LMMSE P6.2, интерполяция).
%     [К9] Coleri et al. (comb-LS).
%
%   Пример:
%     analyze_stage2('numReal', 4, 'snrDbGrid', 0:3:12);

cfg0 = cfg_default();
for i = 1:2:length(varargin)
    cfg0.(varargin{i}) = varargin{i+1};
end
if ~isfield(cfg0, 'seed') || isempty(cfg0.seed), cfg0.seed = 0; end
rng(cfg0.seed);

N    = cfg0.N;
M    = cfg0.M;
k    = log2(M);
numReal    = 4;  if isfield(cfg0,'numReal'), numReal = cfg0.numReal; end
nSymbols   = 1200; if isfield(cfg0,'nSymbols'), nSymbols = cfg0.nSymbols; end
snrDb      = cfg0.snrDbGrid;

switch M, case {2,4}, beta=1; case 16, beta=17/9; otherwise, beta=1; end

% ------------------------------------------------------------------
% A. Профиль ранга SVD-LMMSE (pilot-only)
% ------------------------------------------------------------------
fprintf('=== A. Профиль ранга SVD-LMMSE (pilot-only) ===\n');
cfg = cfg0; cfg.nSymbols = nSymbols; cfg.continuousDelay = true;
cfg.tauRmsSamples = 2; cfg.numPaths = 6;
Np = cfg.numPilots;
pIdx = round(1 + (0:Np-1)*(N-1)/(Np-1));
dIdx = setdiff(1:N, pIdx);
tauN = cfg.tauRmsSamples/N;
Rpp  = channel_cov_freq(N, tauN, 'idx', pIdx);

snrA = [0 8 16];
nmseSvdA = zeros(numel(snrA), Np);
for r = 1:numReal
    H = channel_gen_fading(cfg);
    for q = 1:numel(snrA)
        EsN0 = 10^(snrA(q)/10);
        Hp = H(pIdx,:); w = (randn(size(Hp))+1j*randn(size(Hp)))/sqrt(2*EsN0);
        Hls = Hp + w;
        for pr = 1:Np
            Hs = est_lmmse_svd(Hls, Rpp, pr, EsN0, 1);
            Hsv = interp_linear(Hs, pIdx, N, 'hold');
            nmseSvdA(q, pr) = nmseSvdA(q, pr) + calc_nmse(H(dIdx,:), Hsv(dIdx,:), true(numel(dIdx),1));
        end
    end
end
nmseSvdA = nmseSvdA / numReal;
[optAbs, optP] = min(nmseSvdA, [], 2);
for q = 1:numel(snrA)
    fprintf('  EsN0=%3ddB: opt p=%d, NMSE(p_opt)=%.3e, NMSE(p=D)=%.3e\n', ...
        snrA(q), optP(q), optAbs(q), nmseSvdA(q, Np));
end

% ------------------------------------------------------------------
% B. Влияние числа пилотов
% ------------------------------------------------------------------
fprintf('=== B. Влияние числа пилотов (comb-LMMSE vs LS+linear) ===\n');
npSet = [8 16];
nmseB = zeros(numel(npSet), 2, numel(snrDb)); % [numPilot][method][snr]
for vi = 1:numel(npSet)
    np = npSet(vi);
    cfi = cfg; cfi.numPilots = np;
    pIdxV = round(1 + (0:np-1)*(N-1)/(np-1));
    dIdxV = setdiff(1:N, pIdxV);
    RppV  = channel_cov_freq(N, tauN, 'idx', pIdxV);
    for r = 1:numReal
        H = channel_gen_fading(cfi);
        for s = 1:numel(snrDb)
            EsN0 = 10^(snrDb(s)/10);
            Hp = H(pIdxV,:); wL = (randn(size(Hp))+1j*randn(size(Hp)))/sqrt(2*EsN0);
            Hls = Hp + wL;
            Hlin = interp_linear(Hls, pIdxV, N, 'hold');
            Hlm  = est_lmmse(Hls, pIdxV, dIdxV, tauN, EsN0, 1);
            om = true(numel(dIdxV),1);
            nmseB(vi,1,s) = nmseB(vi,1,s) + calc_nmse(H(dIdxV,:), Hlin(dIdxV,:), om);
            nmseB(vi,2,s) = nmseB(vi,2,s) + calc_nmse(H(dIdxV,:), Hlm, om);
        end
    end
end
nmseB = nmseB / numReal;
for s = 1:numel(snrDb)
    fprintf('  EsN0=%3ddB | Np=8  LS=%.2e LMMSE=%.2e | Np=16 LS=%.2e LMMSE=%.2e\n', ...
        snrDb(s), nmseB(1,1,s), nmseB(1,2,s), nmseB(2,1,s), nmseB(2,2,s));
end

% ------------------------------------------------------------------
% C. Влияние селективности (tauRms)
% ------------------------------------------------------------------
fprintf('=== C. Влияние tauRms (comb-LMMSE vs LS) ===\n');
trSet = [1 2 4];
nmseC = zeros(numel(trSet), 2, numel(snrDb));
for vi = 1:numel(trSet)
    cfi = cfg; cfi.tauRmsSamples = trSet(vi); cfi.numPilots = 8;
    tauNv = trSet(vi)/N;
    pIdxV = round(1 + (0:7)*(N-1)/7); dIdxV = setdiff(1:N, pIdxV);
    for r = 1:numReal
        H = channel_gen_fading(cfi);
        for s = 1:numel(snrDb)
            EsN0 = 10^(snrDb(s)/10);
            Hp = H(pIdxV,:); wL = (randn(size(Hp))+1j*randn(size(Hp)))/sqrt(2*EsN0);
            Hls = Hp + wL;
            Hlin = interp_linear(Hls, pIdxV, N, 'hold');
            Hlm  = est_lmmse(Hls, pIdxV, dIdxV, tauNv, EsN0, 1);
            om = true(numel(dIdxV),1);
            nmseC(vi,1,s) = nmseC(vi,1,s) + calc_nmse(H(dIdxV,:), Hlin(dIdxV,:), om);
            nmseC(vi,2,s) = nmseC(vi,2,s) + calc_nmse(H(dIdxV,:), Hlm, om);
        end
    end
end
nmseC = nmseC / numReal;
for s = 1:numel(snrDb)
    fprintf('  EsN0=%3ddB | tau=1 LS=%.2e LM=%.2e | tau=2 LS=%.2e LM=%.2e | tau=4 LS=%.2e LM=%.2e\n', ...
        snrDb(s), nmseC(1,1,s), nmseC(1,2,s), nmseC(2,1,s), nmseC(2,2,s), nmseC(3,1,s), nmseC(3,2,s));
end

% ------------------------------------------------------------------
% D. Согласованность модели ковариации
% ------------------------------------------------------------------
fprintf('=== D. Согласованность модели ковариации (tauRms=%.0f) ===\n', cfg.tauRmsSamples);
cfi = cfg; cfi.nSymbols = 8000; H = channel_gen_fading(cfi);
Rmeas = (H*H')/size(H,2);
R0    = mean(abs(diag(Rmeas, 0)));
kVec = 0:min(N-1,20);
rMeas = zeros(1,numel(kVec)); rModel = zeros(1,numel(kVec));
for d = 1:numel(kVec)
    rMeas(d)  = mean(abs(diag(Rmeas, kVec(d)))) / R0;
    rModel(d) = abs(1/(1 + 1j*2*pi*(cfg.tauRmsSamples/N)*kVec(d)));   % |r_f[k]|
end
agree = max(abs(rMeas - rModel)./max(rModel,eps));
fprintf('  макс.лаг=%d, отн.макс.рассогласование=%.3f\n', numel(kVec), agree);

% ------------------------------------------------------------------
% Графики
% ------------------------------------------------------------------
% A: профиль ранга.
figure('Name','Этап2-Analyze: ранг SVD');
hleg = [];
for q = 1:numel(snrA)
    semilogy(1:Np, nmseSvdA(q,:), 'o-'); hold on;
    hleg(end+1) = plot(optP(q), optAbs(q), 'kx', 'MarkerSize', 10);
end
grid on; xlabel('ранг p'); ylabel('NMSE (pilot-only SVD)');
legend(hleg, arrayfun(@(e)sprintf('%ddB',e),snrA,'uni',0), 'Location','northeast');
title('Профиль NMSE(p) SVD-LMMSE (pilot-only)');

% B: влияние числа пилотов.
figure('Name','Этап2-Analyze: пилоты');
for vi = 1:2
    semilogy(snrDb, squeeze(nmseB(vi,1,:)), '--o', 'Color', [0.3 0.3 0.3]); hold on;
    semilogy(snrDb, squeeze(nmseB(vi,2,:)), '-o', 'Color', [0.8 0 0]);
end
grid on; xlabel('Es/N0, дБ'); ylabel('NMSE'); title('Влияние числа пилотов (LMMSE vs LS)');
legend({'LS Np=8','LMMSE Np=8','LS Np=16','LMMSE Np=16'},'Location','southwest');

% C: влияние селективности.
figure('Name','Этап2-Analyze: селективность');
for vi = 1:3
    semilogy(snrDb, squeeze(nmseC(vi,1,:)), '--o'); hold on;
    semilogy(snrDb, squeeze(nmseC(vi,2,:)), '-s');
end
grid on; xlabel('Es/N0, дБ'); ylabel('NMSE');
legend({'LS tau=1','LM tau=1','LS tau=2','LM tau=2','LS tau=4','LM tau=4'},'Location','southwest');
title('Влияние tauRms (комп-LMMSE vs LS)');

% D: согласование ковариации.
figure('Name','Этап2-Analyze: ковариация');
stem(kVec, rMeas, 'b', 'Marker','.','DisplayName','эмпирическая'); hold on;
plot(kVec, rModel, 'r-','LineWidth',1.5,'DisplayName','модель |r_f[k]|');
grid on; xlabel('частотный лаг k'); ylabel('|R[k]|'); legend('Location','northeast');
title('Эмпирическая vs модельная частотная ковариация');

end