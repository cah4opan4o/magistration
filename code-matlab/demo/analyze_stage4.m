function analyze_stage4(varargin)
%ANALYZE_STAGE4  Анализ Этапа 4: влияние временной селективности на 2D-Wiener.
%
%   analyze_stage4()          - по умолчанию.
%   analyze_stage4('fDlist',[0.001 0.005 0.02 0.05],'maxPilots',16,...)
%
%   Задачи (калибровка Этапа 4):
%     1. Выигрыш 2D-Wiener над частотным 1D-LMMSE в зависимости от fDnorm
%        (нормированного допплера). Показывает, при каком fDnorm временное
%        окно перестаёт помогать (канал меняется за окно) - порог
%        временной селективности.
%     2. Влияние SNR: выигрыш растёт с шумом (временное усреднение гас.
%        шум), при высоком SNR разница сокращается.
%     3. Влияние numPilots и winTime на NMSE 2D-Wiener.
%
%   Метод: для заданного cfg генерируется канал (Jakes по времени, эксп.
%   PDP по частоте), LS-пилоты, оценивание 1D-LMMSE и 2D-Wiener, сравнение
%   NMSE по data-поднесущим. BER для наглядности берётся на опорном SNR.
%
%   Источники: [К8] 2D-Wiener, [К3] Jakes r_t, [К2/К7] 1D-LMMSE.

cfg = cfg_default();
for i = 1:2:length(varargin), cfg.(varargin{i}) = varargin{i+1}; end
rng(6);

N    = cfg.N; Ncp = cfg.Ncp; M = cfg.M; k = log2(M);
numReal = 3;  if isfield(cfg,'numReal'), numReal=cfg.numReal; end
nSym    = 160; if isfield(cfg,'nSymbolsAn'), nSym=cfg.nSymbolsAn; end

fDlist = [0.001 0.005 0.01 0.02 0.05];
if isfield(cfg,'fDlist'), fDlist = cfg.fDlist; end
snrList = [4 12 20];
if isfield(cfg,'snrAn'), snrList = cfg.snrAn; end
numPilotsList = [4 8 16];
if isfield(cfg,'NPlist'), numPilotsList = cfg.NPlist; end
winList = [0 1 2 3];
if isfield(cfg,'winList'), winList = cfg.winList; end

tauRms = 1; if isfield(cfg,'tauRms'), tauRms=cfg.tauRms; end
tauRmsNorm = tauRms/N;
cfg.continuousDelay = true;
cfg.nSymbols = nSym;
cfg.tauRms   = tauRms;

% Сетка numPilots требуется делить N.
numPilotsList = numPilotsList(mod(N,numPilotsList)==0);

fprintf('=== analyze_stage4: N=%d, tauRms=%.2f, реализаций=%d ===\n', N, tauRms, numReal);

% ---------------------------------------------------------------------
% 1. NMSE(SNR) для сетки fDnorm (winTime=2, numPilots=8)
% ---------------------------------------------------------------------
npRef = 8;
fprintf('\n[1] Выигрыш 2D-Wiener vs 1D-LMMSE по fDnorm (winTime=2, Np=%d)\n', npRef);
fprintf('    Es/N0 | fDnorm | NMSE(1D)  | NMSE(2D) | выигрыш(1D/2D)\n');
pilotIdx = 1:(N/npRef):N;
dataIdx  = setdiff(1:N, pilotIdx);
res1 = zeros(numel(fDlist), numel(snrList));
for fi=1:numel(fDlist)
    fD = fDlist(fi); cfg.fDnorm=fD; cfg.numPilots=npRef;
    for si=1:numel(snrList)
        EsN0 = 10^(snrList(si)/10);
        nm1=0; nm2=0;
        for r=1:numReal
            H = channel_gen_fading(cfg);          % N x nSym
            w = (randn(npRef,nSym)+1j*randn(npRef,nSym))/sqrt(2*EsN0);
            Hp = H(pilotIdx,:) + w;               % LS (pilot |X|=1)
            H1 = est_lmmse(Hp,pilotIdx,(1:N).',tauRmsNorm,EsN0,1);
            H2 = est_2d_wiener(Hp,pilotIdx,fD,tauRmsNorm,EsN0,'targetIdx',(1:N).','winTime',2);
            nm1 = nm1 + calc_nmse(H(dataIdx,:),H1(dataIdx,:));
            nm2 = nm2 + calc_nmse(H(dataIdx,:),H2(dataIdx,:));
        end
        res1(fi,si) = nm1/numReal / (nm2/numReal);   % выигрыш (безразмерн.)
        fprintf(' %5.0f | %5.3f | %9.2e | %9.2e | %6.2f\n', ...
           snrList(si), fD, nm1/numReal, nm2/numReal, res1(fi,si));
    end
end

% ---------------------------------------------------------------------
% 2. NMSE(winTime) при умеренном fD (влияние окна d)
% ---------------------------------------------------------------------
fDfixed = 0.01; cfg.fDnorm=fDfixed; cfg.numPilots=npRef;
EsN0 = 10^(10/10);
fprintf('\n[2] Влияние winTime на 2D-Wiener (fDnorm=%.3f, EsN0=10дБ)\n', fDfixed);
winPrev = 0;
for w_idx = 1:numel(winList)
    wt = winList(w_idx);
    nM2 = 0;
    for r=1:numReal
        H = channel_gen_fading(cfg);
        w = (randn(npRef,nSym)+1j*randn(npRef,nSym))/sqrt(2*EsN0);
        Hp = H(pilotIdx,:)+w;
        H2 = est_2d_wiener(Hp,pilotIdx,fDfixed,tauRmsNorm,EsN0,'targetIdx',(1:N).','winTime',wt);
        nM2 = nM2 + calc_nmse(H(dataIdx,:),H2(dataIdx,:));
    end
    fprintf('    winTime=%d : NMSE 2D = %.3e\n', wt, nM2/numReal);
end

% ---------------------------------------------------------------------
% 3. NMSE(numPilots) при фиксированном fD (влияние комб-плотности)
% ---------------------------------------------------------------------
fprintf('\n[3] Влияние numPilots на 2D-Wiener (fDnorm=%.3f, EsN0=10дБ, winTime=2)\n', fDfixed);
for np = numPilotsList
    pIdx = 1:(N/np):N; dIdx = setdiff(1:N,pIdx);
    cfg.numPilots=np; nM2=0; nM1=0;
    for r=1:numReal
        H = channel_gen_fading(cfg);
        w = (randn(np,nSym)+1j*randn(np,nSym))/sqrt(2*EsN0);
        Hp = H(pIdx,:)+w;
        H1 = est_lmmse(Hp,pIdx,(1:N).',tauRmsNorm,EsN0,1);
        H2 = est_2d_wiener(Hp,pIdx,fDfixed,tauRmsNorm,EsN0,'targetIdx',(1:N).','winTime',2);
        nM1 = nM1 + calc_nmse(H(dIdx,:),H1(dIdx,:));
        nM2 = nM2 + calc_nmse(H(dIdx,:),H2(dIdx,:));
    end
    fprintf('    Np=%2d : NMSE(1D)=%.3e  NMSE(2D)=%.3e  выигрыш=%.2f\n', ...
        np, nM1/numReal, nM2/numReal, (nM1/numReal)/(nM2/numReal));
end

% ---------------------------------------------------------------------
% 4. BER на среднем SNR (сравнение всех методов Этапа 4)
% ---------------------------------------------------------------------
fprintf('\n[4] Demos run_stage4 дают полный BER; здесь контроль BER(8дБ)\n');
fprintf('    (см. fprintf в run_stage4.m)\n');

end