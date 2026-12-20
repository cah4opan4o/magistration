function run_stage5(varargin)
%RUN_STAGE5  Этап 5: робастность оценок к mismatch и робастный FIR (К3).
%
%   run_stage5() использует параметры cfg_default.
%   run_stage5('fDtrue', 0.02, 'tauRms', 1, 'fDproj', 0.05, 'LFIR', 12, ...)
%
%   Два исследования Этапа 5:
%
%   A. Устойчивость к рассогласованию (mismatch) модельных параметров.
%      Для LMMSE (частотный) и 2D-Wiener (частотно-временной) оцениваем
%      канал с ПРОЕКТНЫМИ параметрами, отличающимися от истинных:
%        - рассогласование по fD: проектный fD  = g_f * fD_true;
%        - рассогласование по tau (rms): проектный tau = g_t * tau_true.
%      Показываем NMSE как функцию коэффициентов g_f, g_t и сравниваем с
%      «согласованным» случаем (g=1). Демонстрируем, что LMMSE деградирует
%      при завышенном tau (ковариация «шире» канала), а 2D-Wiener — при
%      заниженном fD (пропуск временного усреднения канала).
%
%   B. Робастный FIR-оценщик Li--Cimini--Sollenberger [К3 ур.(47)-(53)].
%      Проектный дизайн использует равномерный допплеровский спектр
%      (r_bar_t = sinc-ядро) и задержковое окно K0: общий временной FIR
%      в задержковом домене, инвариантный к точным статистикам канала.
%      В comb-кадре частотный эталон Href строится посимвольным 1D-LMMSE,
%      далее применяется робастный FIR по времени. Сравниваем NMSE/BER:
%        - robustFIR:  робастный FIR (консервативные fDproj >= fD_true);
%        - wiener2d:   согласованный 2D-Wiener (эталон, знает точные стат.);
%        - robustFIR_mismatch: робастный FIR с ещё более консервативными
%          границами (имитация неточного знания канала).
%
%   Источники:
%     [К3] Li, Cimini, Sollenberger. Robust Channel Estimation for OFDM
%          Systems with Rapid Dispersive Fading Channels. IEEE TCOM, 1998.
%     [К8] Hoeher et al. (2D-Wiener), [К2/К7] (1D-LMMSE, beta).
%
%   Пример:
%     run_stage5('numReal', 4, 'nSymbolsAn', 200, 'LFIR', 12);

% ---------------------------------------------------------------------
% 1. Параметры
% ---------------------------------------------------------------------
cfg = cfg_default();
for i = 1:2:length(varargin), cfg.(varargin{i}) = varargin{i+1}; end
rng(7);

N     = cfg.N; Ncp = cfg.Ncp; M = cfg.M; k = log2(M);
numReal = 5; if isfield(cfg,'numReal'), numReal=cfg.numReal; end
nSym    = 200; if isfield(cfg,'nSymbolsAn'), nSym=cfg.nSymbolsAn; end
cfg.nSymbols = nSym;

fDtrue = cfg.fDnorm;             % истинный нормированный допплер
% RMS-задержка в ОТСЧЁТАХ (не в секундах!). cfg_default хранит cfg.tauRms=1e-6
% как справочное значение в секундах; здесь берём сэмпловую меру (tauRms=1),
% согласованную с channel_gen_fading(continuousDelay) и моделями ковариации.
tauRms = 1;
if isfield(cfg,'tauRmsSamples'), tauRms=cfg.tauRmsSamples; end
cfg.tauRms   = tauRms;           % в отсчётах, для channel_gen_fading
cfg.continuousDelay = true;

numPilots = cfg.numPilots;
pilotIdx = 1:(N/numPilots):N;
dataIdx  = setdiff(1:N, pilotIdx);
tauRmsNorm = tauRms / N;

% Проектные коэффициенты для исследования mismatch.
gFlist = [1 2 5];        % множители к fD_true для проектного да
gTlist = [1 2 4];        % множители к tau_rms для проектной ковариации
snrRefDb = 10;
if isfield(cfg,'snrRefDb'), snrRefDb=cfg.snrRefDb; end

LFIR = 12;
if isfield(cfg,'LFIR'), LFIR=cfg.LFIR; end
% K0 (задержковое окно): число удерживаемых задержек. Берём полный CP:
% это охватывает всю задержковую опору канала (delays ограничены Ncp),
% исключая вклад отсечки задержек и изолируя эффект временного робастного
% FIR. Более малое K0 давало бы доп. смещение (потеря энергии хвоста PDP).
K0 = Ncp;
if isfield(cfg,'K0'), K0 = cfg.K0; end
K0 = min(max(K0,1), N);

% Проектные границы робастного дизайна [К3] (не зависят от fDtrue - в этом
% робастность). fDproj>=истинных значений быстрых замираний, tauProj с запасом.
fDproj  = 0.02;                         % проектный нормированный допплер
tauProjNorm = 3*tauRmsNorm;             % проектная задержковая граница

fprintf('=== run_stage5: N=%d, Ncp=%d, M=%d, tauRms=%.2f, fDtrue=%.3f ===\n', ...
    N, Ncp, M, tauRms, fDtrue);
fprintf('  пилотов=%d, реализаций=%d, символов=%d, EsN0(опорн)=%d дБ\n', ...
    numPilots, numReal, nSym, snrRefDb);

% ---------------------------------------------------------------------
% A. Исследование чувствительности к mismatch
% ---------------------------------------------------------------------
fprintf('\n[A] Чувствительность к mismatch (EsN0=%d дБ, Np=%d)\n', snrRefDb, numPilots);
EsN0 = 10^(snrRefDb/10);

% A1: mismatch по fD для 2D-Wiener (проектный fD = gF*fDtrue).
fprintf('  [A1] 2D-Wiener: проектный fD = gF*fDtrue (tau согласована)\n');
fprintf('  согласованный случай (gF=1): NMSE(2D) = ... (базовый уровень)\n');
% Согласованная база (gF=1) - один раз.
cfg.fDnorm = fDtrue;
nmBase = 0;
for r=1:numReal
    H  = channel_gen_fading(cfg);
    w  = (randn(numPilots,nSym)+1j*randn(numPilots,nSym))/sqrt(2*EsN0);
    Hp = H(pilotIdx,:)+w;
    Hm = est_2d_wiener(Hp,pilotIdx,fDtrue,tauRmsNorm,EsN0,'targetIdx',(1:N).','winTime',2);
    nmBase = nmBase + calc_nmse(H(dataIdx,:),Hm(dataIdx,:));
end
nmBase = nmBase/numReal;
fprintf('       gF | NMSE(mismatch) | деградация(mis/matched)\n');
for i=1:numel(gFlist)
    gF = gFlist(i);
    if gF == 1
        fprintf('       %.0f | %9.2e |        1.00\n', gF, nmBase);
        continue;
    end
    nm_mis=0;
    for r=1:numReal
        cfg.fDnorm = fDtrue;
        H  = channel_gen_fading(cfg);
        w  = (randn(numPilots,nSym)+1j*randn(numPilots,nSym))/sqrt(2*EsN0);
        Hp = H(pilotIdx,:)+w;
        Hx = est_2d_wiener(Hp,pilotIdx,gF*fDtrue,tauRmsNorm,EsN0,'targetIdx',(1:N).','winTime',2);
        nm_mis = nm_mis + calc_nmse(H(dataIdx,:),Hx(dataIdx,:));
    end
    nm_mis = nm_mis/numReal;
    fprintf('       %.0f | %9.2e | %8.2f\n', gF, nm_mis, nm_mis/nmBase);
end

% A2: mismatch по tau для LMMSE (проектный tau = gT*tau_true, fD не участвует).
fprintf('  [A2] 1D-LMMSE: проектный tau_rms = gT*tau_true (fD не участвует)\n');
% Согласованная база (gT=1) - один раз.
cfg.fDnorm = fDtrue;
nmBaseL = 0;
for r=1:numReal
    H  = channel_gen_fading(cfg);
    w  = (randn(numPilots,nSym)+1j*randn(numPilots,nSym))/sqrt(2*EsN0);
    Hp = H(pilotIdx,:)+w;
    Hm = est_lmmse(Hp,pilotIdx,(1:N).',tauRmsNorm,EsN0,1);
    nmBaseL = nmBaseL + calc_nmse(H(dataIdx,:),Hm(dataIdx,:));
end
nmBaseL = nmBaseL/numReal;
fprintf('       gT | NMSE(mismatch) | деградация(mis/matched)\n');
for j=1:numel(gTlist)
    gT = gTlist(j);
    if gT == 1
        fprintf('       %.0f | %9.2e |        1.00\n', gT, nmBaseL);
        continue;
    end
    nm_mis=0;
    for r=1:numReal
        cfg.fDnorm = fDtrue;
        H  = channel_gen_fading(cfg);
        w  = (randn(numPilots,nSym)+1j*randn(numPilots,nSym))/sqrt(2*EsN0);
        Hp = H(pilotIdx,:)+w;
        Hx = est_lmmse(Hp,pilotIdx,(1:N).',gT*tauRmsNorm,EsN0,1);
        nm_mis = nm_mis + calc_nmse(H(dataIdx,:),Hx(dataIdx,:));
    end
    nm_mis = nm_mis/numReal;
    fprintf('       %.0f | %9.2e | %8.2f\n', gT, nm_mis, nm_mis/nmBaseL);
end

% ---------------------------------------------------------------------
% B. Робастность к изменению fDtrue за НЕИЗМЕННЫЙ дизайн (робастный FIR)
% ---------------------------------------------------------------------
% Ключевое свойство робастного оценщика [К3]: NMSE ограничена (не растёт
% катастрофически) при отклонении истинных статистик от проектных. Здесь
% фиксируем проектные границы (fDproj, tauProj, LFIR, K0) и прогоняем канал
% с разными fDtrue. Сравниваем:
%   robustFIR     - робастный FIR (постоянный дизайн),
%   wiener2d_mis  - 2D-Wiener, который ЗАОЧНО знает fDtrue (оракул; если бы
%                   знали истинные стат. - это нижняя граница), чтобы видеть
%                   цену робастности;
%   lmmse1d       - чисто частотный 1D-LMMSE (контроль; временная обработка
%                   отсутствует).
fprintf('\n[B] Робастность к fDtrue при фиксированном дизайне (EsN0=%d дБ)\n', snrRefDb);
fprintf('    design: fDproj=%.3f, tauProj=%.2f*T, LFIR=%d, K0=%d\n', ...
    fDproj, tauProjNorm*N, LFIR, K0);

fDlistB = [0.001 0.005 0.01 0.02 0.04 0.07];
fprintf('    fDtrue | NMSE(robFIR) | NMSE(2dW-оракул) | NMSE(1dLMMSE)\n');
nmseRob   = zeros(numel(fDlistB),1);
nmseOracl = zeros(numel(fDlistB),1);
nmseLmm   = zeros(numel(fDlistB),1);
for fi=1:numel(fDlistB)
    fDt = fDlistB(fi);
    nR=0; nO=0; nL=0;
    for r=1:numReal
        cfg.fDnorm = fDt;
        H = channel_gen_fading(cfg);
        w = (randn(numPilots,nSym)+1j*randn(numPilots,nSym))/sqrt(2*EsN0);
        Hp = H(pilotIdx,:)+w;
        Href = est_lmmse(Hp,pilotIdx,(1:N).',tauRmsNorm,EsN0,1);
        Hr = est_robust_fir(Href, fDproj, tauProjNorm, EsN0, 'LFIR', LFIR, 'K0', K0);
        Ho = est_2d_wiener(Hp,pilotIdx,fDt,tauRmsNorm,EsN0,'targetIdx',(1:N).','winTime',2);
        Hl = est_lmmse(Hp,pilotIdx,(1:N).',tauRmsNorm,EsN0,1);
        nR=nR+calc_nmse(H(dataIdx,:),Hr(dataIdx,:));
        nO=nO+calc_nmse(H(dataIdx,:),Ho(dataIdx,:));
        nL=nL+calc_nmse(H(dataIdx,:),Hl(dataIdx,:));
    end
    nmseRob(fi)=nR/numReal; nmseOracl(fi)=nO/numReal; nmseLmm(fi)=nL/numReal;
    fprintf('     %5.3f | %9.2e | %9.2e | %9.2e\n', fDt, nmseRob(fi), nmseOracl(fi), nmseLmm(fi));
end

% ---------------------------------------------------------------------
% C. Сводная NMSE/BER(SNR) робастного FIR и 2D при опорном fDtrue
% ---------------------------------------------------------------------
fprintf('\n[C] NMSE/BER по SNR (fDtrue=%.3f, comb: %d пилотов, LFIR=%d)\n', fDtrue, numPilots, LFIR);
snrDb = cfg.snrDbGrid;
nPts  = numel(snrDb);
methodsC = {'robustFIR','wiener2dmatched','robustFIR_cons'};
nMet = numel(methodsC);
acc   = zeros(nMet,2,nPts);
nmsec = zeros(nMet,nPts);
for r=1:numReal
    cfg.fDnorm = fDtrue;
    H = channel_gen_fading(cfg);
    for s=1:nPts
        EsN0s = 10^(snrDb(s)/10);
        bTx = randi([0 1], numel(dataIdx)*k, nSym);
        Xd  = zeros(N,nSym); Xd(dataIdx,:)=mod_map(bTx,M);
        [X,pI,Xp] = pilot_insert(Xd, numPilots, M, pilotIdx);
        xCp = ofdm_modulate(X,Ncp);
        yCp = channel_multipath(xCp,H,N,Ncp);
        w   = (randn(size(yCp))+1j*randn(size(yCp)))*sqrt(1/(2*EsN0s));
        Y   = ofdm_demodulate(yCp+w,Ncp,N);
        Hp  = est_ls_pilot(Y,Xp,pI);
        Href = est_lmmse(Hp,pilotIdx,(1:N).',tauRmsNorm,EsN0s,1);

        Hr1 = est_robust_fir(Href, fDproj, tauProjNorm, EsN0s, 'LFIR', LFIR, 'K0', K0);
        Hr2 = est_2d_wiener(Hp,pilotIdx,fDtrue,tauRmsNorm,EsN0s,'targetIdx',(1:N).','winTime',2);
        Hr3 = est_robust_fir(Href, min(0.5,0.08), 5*tauRmsNorm, EsN0s, 'LFIR', LFIR, 'K0', K0);
        Hess = {Hr1,Hr2,Hr3};
        for m=1:nMet
            Hest = Hess{m};
            nmsec(m,s)=nmsec(m,s)+calc_nmse(H(dataIdx,:),Hest(dataIdx,:));
            if cfg.useMMSE
                Xhat=equalize_mmse(Y(dataIdx,:),Hest(dataIdx,:),1/EsN0s);
            else
                Xhat=equalize_zf(Y(dataIdx,:),Hest(dataIdx,:));
% D: блок-тренинг, робастность к fDtrue.
figure('Name','Этап 5: блок-тренинг робастность');
semilogy(fDlistB,nmseD,'r-o','LineWidth',1.5); hold on;
semilogy(fDlistB,nmseLS,'k--s','LineWidth',1.3); hold on;
grid on; xlabel('fDtrue (норм. допплер)'); ylabel('NMSE');
title(sprintf('Этап 5: блок-тренинг, фикс. дизайн fDproj=%.3f, EsN0=%d дБ',fDproj,snrRefDb));
legend({'robust FIR (пост. дизайн)','LS (без фильтрации)'},'Location','northwest');

end
            bRx=demod_map(Xhat,M);
            [~,ne,nb]=calc_ber(bTx,bRx);
            acc(m,1,s)=acc(m,1,s)+ne; acc(m,2,s)=acc(m,2,s)+nb;
        end
    end
end
nmsec = nmsec/numReal;
berC = squeeze(acc(:,1,:))./max(squeeze(acc(:,2,:)),1);

fprintf('  Es/N0 | NMSE(robFIR) | NMSE(2dW) | NMSE(robcons) | BER(robFIR) | BER(2dW)\n');
for s=1:nPts
    fprintf(' %5.0f | %9.2e | %9.2e | %9.2e | %10.3e | %10.3e\n', ...
        snrDb(s), nmsec(1,s), nmsec(2,s), nmsec(3,s), berC(1,s), berC(2,s));
end

% ---------------------------------------------------------------------
% D. Робастный FIR на БЛОЧНОМ тренинге (канонический сценарий К3)
% ---------------------------------------------------------------------
% В сценарии К3 каждый символ несёт опорные значения на всех поднесущих.
% Здесь ОДИН и тот же дизайн (fDproj, tauProj, LFIR, K0) прогоняется против
% канала с разными fDtrue. Классическое свойство робастности [К3]: NMSE
% остаётся ограниченной и низкой до проектной границы fDproj и только при
% ещё больших fDtrue (нарушение условий выборки) приближается к LS-потолку,
% но не «взрывается». Это и есть выигрыш по сравнению с LS и цена (некое
% ухудшение против «оракула», знающего точные стат.).
fprintf('\n[D] Блочный тренинг: робастный FIR при фиксированном дизайне\n');
fprintf('    design: fDproj=%.3f, tauProj=%.2f*T, LFIR=%d, K0=%d\n', fDproj, tauProjNorm*N, LFIR, K0);
nmseD = zeros(numel(fDlistB),1);
nmseLS= zeros(numel(fDlistB),1);
numRealD = 10;                   % больше реализаций для стабильности NMSE
rng(7);                          % воспроизводимый под-прогон блока D
for fi=1:numel(fDlistB)
    fDt = fDlistB(fi); nR=0; nL=0;
    for r=1:numRealD
        cfg.fDnorm = fDt;
        H = channel_gen_fading(cfg);
        Xref = ones(N,nSym);
        xCp = ofdm_modulate(Xref,Ncp);
        yCp = channel_multipath(xCp,H,N,Ncp);
        w   = (randn(size(yCp))+1j*randn(size(yCp)))*sqrt(1/(2*EsN0));
        Y   = ofdm_demodulate(yCp+w,Ncp,N);
        Hls = Y./Xref;                       % LS на всех тонах (N x nSym)
        Hr  = est_robust_fir(Hls, fDproj, tauProjNorm, EsN0, 'LFIR', LFIR, 'K0', K0);
        nR=nR+calc_nmse(H,Hr); nL=nL+calc_nmse(H,Hls);
    end
    nmseD(fi)=nR/numRealD; nmseLS(fi)=nL/numRealD;
    fprintf('     %5.3f | %9.2e | %9.2e\n', fDt, nmseD(fi), nmseLS(fi));
end

% ---------------------------------------------------------------------
% Визуализация
% ---------------------------------------------------------------------
col = {'r','b','k'}; mk = {'o','d','s'};
% B: NMSE по fDtrue (робастность).
figure('Name','Этап 5: робастность к fDtrue');
semilogy(fDlistB,nmseRob,'r-o','LineWidth',1.4); hold on;
semilogy(fDlistB,nmseOracl,'b-d','LineWidth',1.4); hold on;
semilogy(fDlistB,nmseLmm,'k-s','LineWidth',1.4); hold on;
grid on; xlabel('fDtrue (норм. допплер)'); ylabel('NMSE');
title(sprintf('Этап 5: фиксированный дизайн (fDproj=%.3f), EsN0=%d дБ',fDproj,snrRefDb));
legend({'robustFIR (пост. дизайн)','2D-Wiener (оракул)','1D-LMMSE'},'Location','northwest');

% C: NMSE и BER по SNR.
figure('Name','Этап 5: NMSE по SNR');
for m=1:nMet
    semilogy(snrDb,nmsec(m,:),[col{m} '-' mk{m}],'LineWidth',1.3); hold on;
end
grid on; xlabel('Es/N0, дБ'); ylabel('NMSE');
title(sprintf('Этап 5: NMSE (fDtrue=%.3f, LFIR=%d, K0=%d)',fDtrue,LFIR,K0));
legend(methodsC,'Location','southwest');

figure('Name','Этап 5: BER по SNR');
berAwgn = ber_theory(snrDb,M);
semilogy(snrDb,berAwgn,'k--','LineWidth',1.2); hold on;
for m=1:nMet
    semilogy(snrDb,berC(m,:),[col{m} '-' mk{m}],'LineWidth',1.3); hold on;
end
grid on; xlabel('Es/N0, дБ'); ylabel('BER');
legend([{'AWGN(теор)'},methodsC],'Location','southwest');

% D: блок-тренинг, робастность к fDtrue.
figure('Name','Этап 5: блок-тренинг робастность');
semilogy(fDlistB,nmseD,'r-o','LineWidth',1.5); hold on;
semilogy(fDlistB,nmseLS,'k--s','LineWidth',1.3); hold on;
grid on; xlabel('fDtrue (норм. допплер)'); ylabel('NMSE');
title(sprintf('Этап 5: блок-тренинг, фикс. дизайн fDproj=%.3f, EsN0=%d дБ',fDproj,snrRefDb));
legend({'robust FIR (пост. дизайн)','LS (без фильтрации)'},'Location','northwest');

end