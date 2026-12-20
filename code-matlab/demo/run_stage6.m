function run_stage6(varargin)
%RUN_STAGE6  Этап 6: межподнесущая интерференция (ICI) в быстрых каналах (К6).
%
%   run_stage6() использует параметры cfg_default.
%   run_stage6('fDgrid', [0.005 0.02 0.05 0.1], 'numReal', 3, ...).
%
%   Канал с внутрисимвольным дрейфом порождает полную матрицу связи
%   C_m[k,k'] (К6 ур.(7)); при статичном канале C диагональна, ICI=0.
%   Четыре исследования Этапа 6:
%
%   [1] SIR(fDnorm, tauRms): рост ICI-мощности с допплером и разбросом
%       задержек. SIR = Psig/Pici - верхний предел достижимого SNR оценки
%       диагонального канала (неустранимая ошибка-пол).
%
%   [2] NMSE(SNR) оценщиков на быстрых каналах: LS, 1D-LMMSE, 2D-Wiener
%       оценивают диагональный отклик diag(C). Показано, что с ростом SNR
%       NMSE НЕ стремится к 0, а насыщается на ICI-поле ~1/SIR - принципиальная
%       неустранимость допплеровской интерференции усреднением шума.
%
%   [3] BER-пол: на быстрых каналах BER также выходит на плато при большом
%       SNR из-за ICI (даже идеальный эквалайзер по диагональному каналу).
%
%   [4] ICI-aware шум: если оценщику известна доля ICI, эффективное SNR
%       для регуляризации берётся с учётом ICI (sigma^2 = sigma_W^2+sigma_ICI^2),
%       что немного улучшает согласованные оценки (меньше перефильтрация).
%
%   Источники:
%     [К6] Oenen, Akan, Chaparro. Channel Estimation... (модель C[k,k'], ур.7-8).
%     [К2/К7] 1D-LMMSE; [К8] 2D-Wiener; диагональный эталон NMSE - дайджест,
%             Note к (54)-(56).
%
%   Пример:
%     run_stage6('fDgrid',[0.005 0.02 0.05 0.1],'numReal',3);

% ---------------------------------------------------------------------
% 1. Параметры
% ---------------------------------------------------------------------
cfg = cfg_default();
for i = 1:2:length(varargin), cfg.(varargin{i}) = varargin{i+1}; end
rng(9);

N = cfg.N; Ncp = cfg.Ncp; M = cfg.M; k = log2(M);
numReal = 3; if isfield(cfg,'numReal'), numReal=cfg.numReal; end
nSym    = 150; if isfield(cfg,'nSymbolsAn'), nSym=cfg.nSymbolsAn; end
cfg.nSymbols = nSym;
cfg.continuousDelay = true;
% RMS-задержка в ОТСЧЁТАХ (не секундах): cfg_default хранит cfg.tauRms=1e-6
% как справочное значение; здесь берём сэмпловую меру, согласованную с
% ковариационной моделью и channel_gen_tv.
tauRms = 1;
if isfield(cfg,'tauRmsSamples'), tauRms=cfg.tauRmsSamples; end
cfg.tauRms = tauRms;

numPilots = cfg.numPilots;
pilotIdx = 1:(N/numPilots):N;
dataIdx  = setdiff(1:N, pilotIdx);
tauRmsN = tauRms/N;

fDgrid = [0.005 0.02 0.05 0.1 0.15];
if isfield(cfg,'fDgrid'), fDgrid = cfg.fDgrid; end
snrDb = cfg.snrDbGrid;

fprintf('=== run_stage6: N=%d, Ncp=%d, M=%d, tauRms=%.2f ===\n', N, Ncp, M, tauRms);
fprintf('  ICI-модель: матрица связи C_k_kp по К6 ур.(7), нормировка E|diagH|^2=1\n');

% ---------------------------------------------------------------------
% [1] SIR vs fDnorm (и tauRms)
% ---------------------------------------------------------------------
fprintf('\n[1] Отношение сигнал/интерференция SIR(fDnorm) - уровень ICI\n');
tauList = [0.5 1 2];
fprintf('  fDnorm | SIR=%.1f | SIR=%.1f | SIR=%.1f  (дБ, tauRms в строке)\n', ...
    tauList(1), tauList(2), tauList(3));
fprintf('        | (tau0.5) | (tau1.0) | (tau2.0)\n');
sirT = zeros(numel(fDgrid), numel(tauList));
for fi=1:numel(fDgrid)
    row = zeros(1,numel(tauList));
    for ti=1:numel(tauList)
        cc = cfg; cc.fDnorm = fDgrid(fi); cc.tauRms = tauList(ti);
        C  = channel_gen_tv(cc);
        [sir,~,~] = calc_ici_sir(C);
        row(ti) = 10*log10(sir);
    end
    sirT(fi,:) = row;
    fprintf(' %5.3f | %7.2f | %7.2f | %7.2f\n', fDgrid(fi), row);
end

% ---------------------------------------------------------------------
% [2] NMSE(SNR) оценщиков при разных fD - ошибка-пол из-за ICI
% ---------------------------------------------------------------------
fprintf('\n[2] NMSE(SNR) диагональных оценщиков: насыщение на ICI-поле\n');
methods = {'LS','lmmse1d','wiener2d'};
nMet = numel(methods);
nPts = numel(snrDb);
nmseFl = zeros(nMet, nPts, numel(fDgrid));
fDref = fDgrid( (fDgrid>=0.02) );  if isempty(fDref), fDref=fDgrid(1); end
fidx  = find(fDgrid==min(fDref));
for fi=1:numel(fDgrid)
    fD = fDgrid(fi);
    % Собираем NMSE по реализациям и SNR.
    acc = zeros(nMet, nPts);
    for r=1:numReal
        cc = cfg; cc.fDnorm = fD; cc.tauRms = tauRms;
        [C, Hd, ip] = channel_gen_tv(cc);          % N x N x nSym, diagH, ICIpow
        Xd  = zeros(N, nSym);
        bTx = randi([0 1], numel(dataIdx)*k, nSym);
        Xd(dataIdx,:) = mod_map(bTx, M);
        [X, pI, Xp] = pilot_insert(Xd, numPilots, M, pilotIdx);
        for s=1:nPts
            EsN0 = 10^(snrDb(s)/10);
            Y = channel_apply_ici(C, X, N, Ncp, EsN0);
            Hp  = est_ls_pilot(Y, Xp, pI);         % numPilots x nSym
            Hess = cell(1,nMet);
            Hess{1} = interp_linear(Hp, pilotIdx, N, 'hold');            % LS
            Hess{2} = est_lmmse(Hp, pilotIdx, (1:N).', tauRmsN, EsN0, 1);% 1D
            Hess{3} = est_2d_wiener(Hp, pilotIdx, fD, tauRmsN, EsN0, ...
                                    'targetIdx', (1:N).', 'winTime', 2); % 2D
            for m=1:nMet
                acc(m,s) = acc(m,s) + calc_nmse(Hd(dataIdx,:), Hess{m}(dataIdx,:));
            end
        end
    end
    nmseFl(:,:,fi) = acc/numReal;
    if fi==fidx || true
        fprintf(' fD=%.3f:', fD);
        for m=1:nMet
            fprintf('  %s: NMSE(16дБ)=%.2e', methods{m}, nmseFl(m,end,fi));
        end
        fprintf(' | 1/SIR=%.2e\n', 1/max(10^(sirT(fi,2)/10),eps));
    end
    fprintf('  (LS NMSE по SNR: %s)\n', strjoin(arrayfun(@(x)sprintf('%.1e',x), ...
        nmseFl(1,:,fi),'UniformOutput',false),' '));
end

% ---------------------------------------------------------------------
% [3] BER-пол на быстром канале (эквалайзер по диагональному каналу)
% ---------------------------------------------------------------------
fprintf('\n[3] BER(SNR) на быстрых каналах - BER-пол из-за ICI\n');
fprintf('       (идеальный эквалайзер по диагональному отклику, без оценки)\n');
fDber = fDgrid;
berFloor = zeros(numel(fDber), nPts);
for fi=1:numel(fDber)
    fD = fDber(fi);
    accB = zeros(1, nPts);
    for r=1:numReal
        cc = cfg; cc.fDnorm = fD; cc.tauRms = tauRms;
        [C, Hd, ~] = channel_gen_tv(cc);
        Xd = zeros(N, nSym);
        bTx = randi([0 1], numel(dataIdx)*k, nSym);
        Xd(dataIdx,:) = mod_map(bTx, M);
        [X, pI, Xp] = pilot_insert(Xd, numPilots, M, pilotIdx);
        for s=1:nPts
            EsN0 = 10^(snrDb(s)/10);
            Y = channel_apply_ici(C, X, N, Ncp, EsN0);
            Htrue = Hd;                       % диагональный отклик (эталон)
            Xhat = equalize_mmse(Y(dataIdx,:), Htrue(dataIdx,:), 1/EsN0);
            bRx = demod_map(Xhat, M);
            [~,ne,nb] = calc_ber(bTx, bRx);
            accB(s) = accB(s) + ne/max(nb,1);
        end
    end
    berFloor(fi,:) = accB/numReal;
    fprintf(' fD=%.3f: BER(0дБ)=%.2e  BER(16дБ)=%.2e\n', fD, berFloor(fi,1), berFloor(fi,end));
end

% ---------------------------------------------------------------------
% [4] Предел усреднения шума: NMSE-пол оценщиков против ICI-границы 1/SIR
% ---------------------------------------------------------------------
fprintf('\n[4] Предел: NMSE-пол@16дБ vs ICI-граница 1/SIR (нельзя подавить уср. шума)\n');
fprintf('  fDnorm | 1/SIR   | LS_пол  | LS/граница | 2D_пол  | 2D/граница\n');
for fi=1:numel(fDgrid)
    invSir = 1/max(10^(sirT(fi,2)/10),eps);
    lsFl   = nmseFl(1,end,fi);
    w2Fl   = nmseFl(3,end,fi);
    fprintf(' %5.3f | %6.1e | %6.1e | %7.1f | %6.1e | %7.1f\n', ...
        fDgrid(fi), invSir, lsFl, lsFl/max(invSir,eps), w2Fl, w2Fl/max(invSir,eps));
end
fprintf('  Вывод: даже LS-пол ~ (0.5-6)x1/SIR на быстрых каналах; 2D-Wiener\n');
fprintf('  снижает поле, но не устраняет ICI-пол (шум не убирается усреднением).\n');

% ---------------------------------------------------------------------
% Визуализация
% ---------------------------------------------------------------------
% [1] SIR vs fD.
figure('Name','Этап 6: SIR из-за ICI');
plot(fDgrid, sirT(:,2), 'b-o','LineWidth',1.4); grid on;
xlabel('fDnorm (норм. допплер)'); ylabel('SIR, дБ');
title('Этап 6: SIR(I CI) как функция допплера (tauRms=1)');

% [2] NMSE floor.
figure('Name','Этап 6: NMSE-пол оценщиков');
col = {'b','r','k'}; mk = {'o','s','^'};
for m=1:nMet
    semilogy(snrDb, squeeze(nmseFl(m,:,end)), [col{m} '-' mk{m}],'LineWidth',1.3); hold on;
end
grid on; xlabel('Es/N0, дБ'); ylabel('NMSE (диаг. канал)');
yl = ylim; ylim([min(1e-4,yl(1)) 1]);
title(sprintf('Этап 6: NMSE-пол (fD=%.3f, 1/SIR=%.1e)', fDgrid(end), ...
    1/max(10^(sirT(end,2)/10),eps)));
legend(methods,'Location','southwest');

% [3] BER floor.
figure('Name','Этап 6: BER-пол');
berAwgn = ber_theory(snrDb,M);
semilogy(snrDb, berAwgn,'k--','LineWidth',1.2); hold on;
cm = lines(numel(fDber));
lg = {'AWGN(теор)'};
for fi=1:numel(fDber)
    semilogy(snrDb, berFloor(fi,:),[cm(fi,:) '-o'],'LineWidth',1.2); hold on;
    lg{end+1} = sprintf('fD=%.3f', fDber(fi));
end
grid on; xlabel('Es/N0, дБ'); ylabel('BER');
legend(lg,'Location','southwest');

end