function analyze_stage1(varargin)
%ANALYZE_STAGE1  Анализ Этапа 1: чувствительность DFT-отсечения, края интерполяции, PDP.
%
%   analyze_stage1() использует параметры cfg_default.
%   analyze_stage1('numPilots', 8, 'snrDb', 20, ...) переопределяет.
%
%   Содержит три исследования:
%     1) Профиль NMSE в зависимости от длины окна задержек Ld для
%        DFT-отсечения (при фиксированной точке SNR) - показывается
%        оптимальное Ld и цена ошибки при его смещении.
%     2) NMSE по поднесущим для LS+linear и LS+linear+DFT - выявляется
%        вклад краёв интерполяции (правила 'hold').
%     3) Сравнение PDP 'exp' и 'uni' по NMSE и BER.
%
%   Эти аспекты важны для Этапов 1-3: обработка краёв (§4.2) и выбор окна
%   задержек фиксируются перед полным сравнением методов.
%
%   Источники:
%     [К1] van de Beek (delay-domain окно, отсечение).
%     [К7] Cho et al. (DFT-отсечение, интерполяция).
%
%   Пример:
%     analyze_stage1('numPilots', 8, 'M', 4);

% ---------------------------------------------------------------------
% 1. Параметры и подготовка
% ---------------------------------------------------------------------
cfg = cfg_default();
for i = 1:2:length(varargin)
    cfg.(varargin{i}) = varargin{i+1};
end
rng(0);

N         = cfg.N;
Ncp       = cfg.Ncp;
M         = cfg.M;
k         = log2(M);
numPilots = cfg.numPilots;
nSymbols  = 1200;
cfg.nSymbols = nSymbols;              % согласовать число символов с каналом
snrDbRef  = 16;                       % точка SNR для анализа Ld и потонусного NMSE
numReal   = 4;

pilotIdx  = round(1 + (0:numPilots-1)* (N-1) / (numPilots-1));
Xp        = ones(numPilots, 1);
dataIdx   = setdiff(1:N, pilotIdx);
EsN0      = 10^(snrDbRef/10);

% ---------------------------------------------------------------------
% 2. Исследование 1: профиль NMSE(Ld)
% ---------------------------------------------------------------------
LdGrid = 1:Ncp;
nmsePerLd = zeros(1, Ncp);
Hc = channel_gen_fading(cfg);          % одна реализация канала

% Прозон для фиксированных данных/шума (одна реализация прогона).
bTx   = randi([0 1], numel(dataIdx)*k, nSymbols);
Xdata = zeros(N, nSymbols); Xdata(dataIdx,:) = mod_map(bTx, M);
[X, ~, ~] = pilot_insert(Xdata, numPilots, M);
xCp = ofdm_modulate(X, Ncp);
yCp = channel_multipath(xCp, Hc, N, Ncp);
w   = (randn(size(yCp)) + 1j*randn(size(yCp))) * sqrt(1/(2*EsN0));
Y   = ofdm_demodulate(yCp + w, Ncp, N);

Hp    = est_ls_pilot(Y, Xp, pilotIdx);
Hlin  = interp_linear(Hp, pilotIdx, N, 'hold');
om    = true(numel(dataIdx),1);
for ld = 1:Ncp
    Hd = est_dft_trunc(Hlin, ld);
    nmsePerLd(ld) = calc_nmse(Hc(dataIdx,:), Hd(dataIdx,:), om);
end

% Reference NMSE линейной интерполяции (без отсечения).
nmseLinRef = calc_nmse(Hc(dataIdx,:), Hlin(dataIdx,:), om);
[~, bestLd] = min(nmsePerLd);   % индекс оптимального окна

fprintf('=== Исследование 1: NMSE от окна Ld (DFT-отсечение), Es/N0=%d дБ ===\n', snrDbRef);
fprintf('  LS+linear NMSE = %.3e | лучший DFT NMSE = %.3e при Ld=%d\n', ...
    nmseLinRef, min(nmsePerLd), bestLd);
fprintf('  Ld : NMSE\n');
for ld = [1 2 3 bestLd round(Ncp/2) Ncp-2 Ncp]
    ld = max(1,min(Ncp,ld));
    fprintf('  %3d : %.3e\n', ld, nmsePerLd(ld));
end

figure('Name','Этап 1: NMSE(Ld)');
semilogy(1:Ncp, nmsePerLd, 'b-o'); grid on;
xlabel('окно задержек Ld'); ylabel('NMSE'); 
title(sprintf('Чувствительность DFT-отсечения к Ld (Es/N0=%d дБ)', snrDbRef));
yl = ylim; hold on;
line([1 Ncp],[nmseLinRef nmseLinRef],'Color','k','LineStyle','--','LineWidth',1.2);
legend('DFT-отсечение','LS+linear (ref)','Location','north');

% ---------------------------------------------------------------------
% 3. Исследование 2: NMSE по поднесущим (края)
% ---------------------------------------------------------------------
% Накопление по реализациям возтримеро и по символам.
sumDen = zeros(N,1); sumNumLin = zeros(N,1); sumNumDft = zeros(N,1);
for r = 1:numReal
    Hr = channel_gen_fading(cfg);
    bR = randi([0 1], numel(dataIdx)*k, nSymbols);
    Xd = zeros(N, nSymbols); Xd(dataIdx,:) = mod_map(bR, M);
    [Xx,~,~] = pilot_insert(Xd, numPilots, M);
    xc = ofdm_modulate(Xx, Ncp);
    yc = channel_multipath(xc, Hr, N, Ncp);
    wr = (randn(size(yc)) + 1j*randn(size(yc))) * sqrt(1/(2*EsN0));
    YY = ofdm_demodulate(yc + wr, Ncp, N);
    Hp2 = est_ls_pilot(YY, Xp, pilotIdx);
    Hl2 = interp_linear(Hp2, pilotIdx, N, 'hold');
    Hd2 = est_dft_trunc(Hl2, bestLd);
    sumDen   = sumDen + sum(abs(Hr).^2, 2);
    sumNumLin = sumNumLin + sum(abs(Hl2 - Hr).^2, 2);
    sumNumDft = sumNumDft + sum(abs(Hd2 - Hr).^2, 2);
end
nmsePerToneLin = sumNumLin ./ sumDen;
nmsePerToneDft = sumNumDft ./ sumDen;

fprintf('\n=== Исследование 2: NMSE по поднесущим, Es/N0=%d дБ ===\n', snrDbRef);
fprintf('  сред/мед/макс NMSE(lin): %.3e / %.3e / %.3e\n', ...
    mean(nmsePerToneLin), median(nmsePerToneLin), max(nmsePerToneLin));
fprintf('  сред/мед/макс NMSE(dft): %.3e / %.3e / %.3e\n', ...
    mean(nmsePerToneDft), median(nmsePerToneDft), max(nmsePerToneDft));

figure('Name','Этап 1: NMSE по поднесущим');
plot(1:N, 10*log10(nmsePerToneLin), 'b-o', 'MarkerSize',3); hold on;
plot(1:N, 10*log10(nmsePerToneDft), 'r-s', 'MarkerSize',3);
grid on; xlabel('поднесущая'); ylabel('NMSE, дБ');
title('NMSE по поднесущим (края интерполяции)');
legend('LS+linear','LS+linear+DFT','Location','north');
% Отметим позиции пилотов.
for p = pilotIdx
    xline(p, 'k--');
end

% ---------------------------------------------------------------------
% 4. Исследование 3: сравнение PDP 'exp' vs 'uni'
% ---------------------------------------------------------------------
pdpTypes = {'exp','uni'};
nmsePdp = zeros(2, numel(snrDbRef));
berPdp  = zeros(2, numel(snrDbRef));

fprintf('\n=== Исследование 3: PDP exp vs uni (NMSE/BER, Ld подобран по NMSE) ===\n');
for pi = 1:2
    cfgP = cfg; cfgP.pdpType = pdpTypes{pi};

    % Подбор оптимального Ld для данного PDP (по одной точке SNR).
    Hpz = channel_gen_fading(cfgP);
    bZ  = randi([0 1], numel(dataIdx)*k, nSymbols);
    XdZ = zeros(N, nSymbols); XdZ(dataIdx,:) = mod_map(bZ, M);
    [XxZ,~,~] = pilot_insert(XdZ, numPilots, M);
    xcZ = ofdm_modulate(XxZ, Ncp);
    ycZ = channel_multipath(xcZ, Hpz, N, Ncp);
    wrZ = (randn(size(ycZ)) + 1j*randn(size(ycZ))) * sqrt(1/(2*EsN0));
    YYZ = ofdm_demodulate(ycZ + wrZ, Ncp, N);
    HpZ = est_ls_pilot(YYZ, Xp, pilotIdx);
    HlZ = interp_linear(HpZ, pilotIdx, N, 'hold');
    nlZ = calc_nmse(Hpz(dataIdx,:), HlZ(dataIdx,:), om);
    nL  = zeros(1,Ncp);
    for ld = 1:Ncp
        HdL = est_dft_trunc(HlZ, ld);
        nL(ld) = calc_nmse(Hpz(dataIdx,:), HdL(dataIdx,:), om);
    end
    [~, bestLdP] = min(nL);   % индекс оптимального окна для данного PDP

    % Расчёт BER и NMSE с подобранным Ld по нескольким реализациям.
    nE = 0; nB = 0; nm = 0;
    for r = 1:numReal
        Hpdp = channel_gen_fading(cfgP);
        bR = randi([0 1], numel(dataIdx)*k, nSymbols);
        Xd = zeros(N, nSymbols); Xd(dataIdx,:) = mod_map(bR, M);
        [Xx,~,~] = pilot_insert(Xd, numPilots, M);
        xc = ofdm_modulate(Xx, Ncp);
        yc = channel_multipath(xc, Hpdp, N, Ncp);
        wr = (randn(size(yc)) + 1j*randn(size(yc))) * sqrt(1/(2*EsN0));
        YY = ofdm_demodulate(yc + wr, Ncp, N);
        Hp2 = est_ls_pilot(YY, Xp, pilotIdx);
        Hl2 = interp_linear(Hp2, pilotIdx, N, 'hold');
        Hd2 = est_dft_trunc(Hl2, bestLdP);
        nm = nm + calc_nmse(Hpdp(dataIdx,:), Hd2(dataIdx,:), om);
        Xhat = equalize_zf(YY(dataIdx,:), Hd2(dataIdx,:));
        bRx = demod_map(Xhat, M);
        [~, ne, nb] = calc_ber(bR, bRx);
        nE = nE + ne; nB = nB + nb;
    end
    nmsePdp(pi,1)  = nm/numReal;
    berPdp(pi,1)   = nE/nB;
    fprintf('  PDP %-4s : Ld*=%2d, NMSE(dft)=%.3e, BER=%.3e\n', ...
        pdpTypes{pi}, bestLdP, nmsePdp(pi,1), berPdp(pi,1));
end

if nargout > 0
    out.nmsePerLd   = nmsePerLd;
    out.bestLd      = bestLd;
    out.nmsePerToneLin = nmsePerToneLin;
    out.nmsePerToneDft = nmsePerToneDft;
    out.nmsePdp = nmsePdp;
    out.berPdp  = berPdp;
end

end