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
%   [1] SIR по сетке доплера и задержек.
%   [2] NMSE оценок diag(C) и отношение энергий ICI/сигнал на тех же C.
%   [3] BER с известной диагональю.
%   [4] Контроль LS без шума с ICI и без неё.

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
tauRms = delay_samples(cfg);
cfg.tauRmsSamples = tauRms;

numPilots = cfg.numPilots;
pilotIdx = comb_indices(N,numPilots);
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
        cc = rmfield(cfg,intersect(fieldnames(cfg),{'tauRms','tauRmsSec'})); cc.fDnorm = fDgrid(fi); cc.tauRmsSamples = tauList(ti);
        C  = channel_gen_tv(cc);
        [sir,~,~] = calc_ici_sir(C);
        row(ti) = 10*log10(sir);
    end
    sirT(fi,:) = row;
    fprintf(' %5.3f | %7.2f | %7.2f | %7.2f\n', fDgrid(fi), row);
end

% ---------------------------------------------------------------------
% [2] NMSE(SNR) оценщиков при разных fD - оценка при наличии ICI
% ---------------------------------------------------------------------
fprintf('\n[2] NMSE(SNR) диагональных оценщиков: с учётом ICI\n');
methods = {'LS','lmmse1d','wiener2d'};
nMet = numel(methods);
nPts = numel(snrDb);
nmseFl = zeros(nMet, nPts, numel(fDgrid));
invSir = zeros(size(fDgrid));
controls = zeros(numel(fDgrid),2);
for fi=1:numel(fDgrid)
    fD = fDgrid(fi);
    % Собираем NMSE по реализациям и SNR.
    acc = zeros(nMet, nPts); ici=0; signal=0;
    for r=1:numReal
        cc = cfg; cc.fDnorm = fD; cc.tauRmsSamples = tauRms;
        [C, Hd, ip] = channel_gen_tv(cc);          % N x N x nSym, diagH, ICIpow
        Xd  = zeros(N, nSym);
        bTx = randi([0 1], numel(dataIdx)*k, nSym);
        Xd(dataIdx,:) = mod_map(bTx, M);
        [X, pI, Xp] = pilot_insert(Xd, numPilots, M, pilotIdx);
        [~,piNow,psNow] = calc_ici_sir(C);
        ici = ici + piNow; signal = signal + psNow;
        Yref = {Hd.*X,channel_apply_ici(C,X,N,Ncp)};
        for j=1:2
            pilotLS = est_ls_pilot(Yref{j},Xp,pI);
            Hls = interp_linear(pilotLS,pilotIdx,N,'hold');
            controls(fi,j) = controls(fi,j) + calc_nmse(Hd(dataIdx,:),Hls(dataIdx,:))/numReal;
        end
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
    invSir(fi) = ici/signal;
    fprintf(' fD=%.3f, Es/N0=%g дБ, 1/SIR=%.3e',fD,snrDb(end),invSir(fi));
    for m=1:nMet
        fprintf('  %s NMSE=%.3e', methods{m}, nmseFl(m,end,fi));
    end
    fprintf('\n');
    fprintf('  (LS NMSE по SNR: %s)\n', strjoin(arrayfun(@(x)sprintf('%.1e',x), ...
        nmseFl(1,:,fi),'UniformOutput',false),' '));
end

% ---------------------------------------------------------------------
% [3] BER на быстром канале (эквалайзер по диагональному каналу)
% ---------------------------------------------------------------------
fprintf('\n[3] BER(SNR) на быстрых каналах - BER из-за ICI\n');
fprintf('       (идеальный эквалайзер по диагональному отклику, без оценки)\n');
fDber = fDgrid;
berFloor = zeros(numel(fDber), nPts);
for fi=1:numel(fDber)
    fD = fDber(fi);
    accB = zeros(1, nPts);
    for r=1:numReal
        cc = cfg; cc.fDnorm = fD; cc.tauRmsSamples = tauRms;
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
    fprintf(' fD=%.3f: BER(%g дБ)=%.2e  BER(%g дБ)=%.2e\n', fD, snrDb(1),berFloor(fi,1),snrDb(end),berFloor(fi,end));
end

% ---------------------------------------------------------------------
fprintf('\n[4] Без шума: fDnorm | ICI/сигнал | NMSE LS без ICI | NMSE LS с ICI\n');
for fi=1:numel(fDgrid)
    fprintf('%g | %.4g | %.4g | %.4g\n',fDgrid(fi),invSir(fi),controls(fi,:));
end

% Визуализация
% ---------------------------------------------------------------------
% [1] SIR vs fD.
figure('Name','Этап 6: SIR из-за ICI');
plot(fDgrid, sirT(:,2), 'b-o','LineWidth',1.4); grid on;
xlabel('fDnorm (норм. допплер)'); ylabel('SIR, дБ');
title('Этап 6: SIR(ICI) как функция допплера (tauRms=1)');

% [2] NMSE floor.
figure('Name','Этап 6: NMSE оценщиков');
col = {'b','r','k'}; mk = {'o','s','^'};
for m=1:nMet
    semilogy(snrDb, squeeze(nmseFl(m,:,end)), [col{m} '-' mk{m}],'LineWidth',1.3); hold on;
end
grid on; xlabel('Es/N0, дБ'); ylabel('NMSE (диаг. канал)');

title(sprintf('Этап 6: NMSE (fD=%.3f, 1/SIR=%.1e)', fDgrid(end), ...
    invSir(end)));
legend(methods,'Location','southwest');

% [3] BER floor.
figure('Name','Этап 6: BER');
berAwgn = ber_theory(snrDb,M);
semilogy(snrDb, berAwgn,'k--','LineWidth',1.2); hold on;
cm = lines(numel(fDber));
lg = {awgn_label(M)};
for fi=1:numel(fDber)
    semilogy(snrDb, berFloor(fi,:),'-o','Color',cm(fi,:),'LineWidth',1.2); hold on;
    lg{end+1} = sprintf('fD=%.3f', fDber(fi));
end
grid on; xlabel('Es/N0, дБ'); ylabel('BER');
legend(lg,'Location','southwest');

end