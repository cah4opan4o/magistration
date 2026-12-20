function analyze_stage3(varargin)
%ANALYZE_STAGE3  Исследования для Этапа 3: интерполяторы comb-типа.
%
%   analyze_stage3() использует cfg_default и стабильные размеры прогонов.
%   analyze_stage3('numReal', 4, 'nSymbols', 1500, ...).
%
%   Исследования:
%     A. Превосходство интерполятора vs шум пилотов: NMSE линейной, сплайна
%        и DFT в зависимости от Es/N0. Показать, где линейная устойчива
%        (низкое SNR), а где нелинейные выигрывают (высокое SNR, малый шум).
%     B. Число пилотов (numPilots = 8, 16, 32): сравнение NMSE интерполяторов.
%     C. Селективность (tauRms = 0.5, 1, 2): выбор интерполятора при разных
%        скоростях изменения канала.
%     D. Длина FIR Lfir: NMSE FIR-интерполятора от длины окна, сходимость
%        к идеальной DFT-интерполяции при росте Lfir.
%
%   Вывод: таблицы NMSE и графики-исследования.
%
%   Источники:
%     [К7] Cho et al. (сплайн, интерполяция).
%     [К9] Coleri et al. (linear, quad, FIR, DFT интерполяции).
%
%   Пример:
%     analyze_stage3('numReal', 3);

cfg0 = cfg_default();
for i = 1:2:length(varargin)
    cfg0.(varargin{i}) = varargin{i+1};
end
if ~isfield(cfg0,'seed') || isempty(cfg0.seed), cfg0.seed = 0; end
rng(cfg0.seed);

N  = cfg0.N;
M  = cfg0.M;
k  = log2(M);
numReal  = 4;  if isfield(cfg0,'numReal'),  numReal  = cfg0.numReal; end
nSymbols = 1500; if isfield(cfg0,'nSymbols'), nSymbols = cfg0.nSymbols; end
snrDb    = cfg0.snrDbGrid;

methods = {'linear','spline','dft'};

% ------------------------------------------------------------------
% A. NMSE интерполяторов от SNR (Np=16, tau=1)
% ------------------------------------------------------------------
fprintf('=== A. NMSE(SNR): linear/spline/dft, Np=16, tau=1 ===\n');
cfgA = cfg0; cfgA.nSymbols = nSymbols; cfgA.continuousDelay = true;
cfgA.tauRmsSamples = 1; cfgA.numPaths = 6; cfgA.numPilots = 16;
NpA = cfgA.numPilots; Lp = N/NpA;
pA = 1:Lp:N;
dA = setdiff(1:N, pA); om = true(numel(dA),1);
nmseA = zeros(numel(methods), numel(snrDb));
for r = 1:numReal
    H = channel_gen_fading(cfgA);
    for s = 1:numel(snrDb)
        EsN0 = 10^(snrDb(s)/10);
        Hls = H(pA,:) + (randn(NpA,nSymbols)+1j*randn(NpA,nSymbols))/sqrt(2*EsN0);
        for m = 1:numel(methods)
            He = feval(['interp_' methods{m}], Hls, pA, N, 'hold');
            nmseA(m,s) = nmseA(m,s) + calc_nmse(H(dA,:), He(dA,:), om);
        end
    end
end
nmseA = nmseA / numReal;
for s = 1:numel(snrDb)
    fprintf('  %5.1f dB | lin=%.3e spline=%.3e dft=%.3e\n', snrDb(s), nmseA(1,s), nmseA(2,s), nmseA(3,s));
end

% ------------------------------------------------------------------
% B. Влияние числа пилотов (tau=1, SNR=10dB)
% ------------------------------------------------------------------
fprintf('=== B. NMSE по числу пилотов (SNR=10dB, tau=1) ===\n');
npSet = [8 16 32];
EsB = 10^(10/10);
nmseB = zeros(numel(npSet), 3);   % [np][method]
cfgB = cfg0; cfgB.nSymbols = nSymbols; cfgB.continuousDelay = true;
cfgB.tauRmsSamples = 1; cfgB.numPaths = 6;
for vi = 1:numel(npSet)
    np = npSet(vi); LpB = N/np; pB = 1:LpB:N; dB = setdiff(1:N,pB);
    omB = true(numel(dB),1);
    cfgB.numPilots = np;
    for r = 1:numReal
        H = channel_gen_fading(cfgB);
        Hls = H(pB,:) + (randn(np,nSymbols)+1j*randn(np,nSymbols))/sqrt(2*EsB);
        for m = 1:3
            He = feval(['interp_' methods{m}], Hls, pB, N, 'hold');
            nmseB(vi,m) = nmseB(vi,m) + calc_nmse(H(dB,:), He(dB,:), omB);
        end
    end
end
nmseB = nmseB / numReal;
for vi = 1:numel(npSet)
    fprintf('  Np=%2d | lin=%.3e spline=%.3e dft=%.3e\n', npSet(vi), nmseB(vi,1), nmseB(vi,2), nmseB(vi,3));
end

% ------------------------------------------------------------------
% C. Влияние селективности (Np=16, SNR=10dB)
% ------------------------------------------------------------------
fprintf('=== C. NMSE по tauRms (Np=16, SNR=10dB) ===\n');
trSet = [0.5 1 2];
nmseC = zeros(numel(trSet), 3);
cfgC = cfg0; cfgC.nSymbols = nSymbols; cfgC.continuousDelay = true;
cfgC.numPaths = 6; cfgC.numPilots = 16;
pC = 1:4:N; dC = setdiff(1:N,pC); omC = true(numel(dC),1);
EsC = 10^(10/10);
for vi = 1:numel(trSet)
    cfgC.tauRmsSamples = trSet(vi);
    for r = 1:numReal
        H = channel_gen_fading(cfgC);
        Hls = H(pC,:) + (randn(16,nSymbols)+1j*randn(16,nSymbols))/sqrt(2*EsC);
        for m = 1:3
            He = feval(['interp_' methods{m}], Hls, pC, N, 'hold');
            nmseC(vi,m) = nmseC(vi,m) + calc_nmse(H(dC,:), He(dC,:), omC);
        end
    end
end
nmseC = nmseC / numReal;
for vi = 1:numel(trSet)
    fprintf('  tau=%.1f | lin=%.3e spline=%.3e dft=%.3e\n', trSet(vi), nmseC(vi,1), nmseC(vi,2), nmseC(vi,3));
end

% ------------------------------------------------------------------
% D. Длина FIR (Np=16, tau=1, SNR=10dB) - сходимость к DFT
% ------------------------------------------------------------------
fprintf('=== D. NMSE FIR-интерполяции от Lfir (Np=16, SNR=10dB) ===\n');
EsD = 10^(10/10);
cfgD = cfg0; cfgD.nSymbols = nSymbols; cfgD.continuousDelay = true;
cfgD.tauRmsSamples = 1; cfgD.numPaths = 6; cfgD.numPilots = 16;
pD = 1:4:N; dD = setdiff(1:N,pD); omD = true(numel(dD),1);
LfirSet = [5 9 17 33 65];
nmseD = zeros(numel(LfirSet), 1);
for r = 1:numReal
    H = channel_gen_fading(cfgD);
    Hls = H(pD,:) + (randn(16,nSymbols)+1j*randn(16,nSymbols))/sqrt(2*EsD);
    for vi = 1:numel(LfirSet)
        He = interp_fir(Hls, pD, N, LfirSet(vi), 'hann');
        nmseD(vi) = nmseD(vi) + calc_nmse(H(dD,:), He(dD,:), omD);
    end
end
nmseD = nmseD / numReal;
for vi = 1:numel(LfirSet)
    fprintf('  Lfir=%3d | NMSE fir=%.3e\n', LfirSet(vi), nmseD(vi));
end

% ------------------------------------------------------------------
% Графики
% ------------------------------------------------------------------
figure('Name','Этап3-Analyze: SNR');
semilogy(snrDb, nmseA(1,:),'b-o'); hold on;
semilogy(snrDb, nmseA(2,:),'r-s'); semilogy(snrDb, nmseA(3,:),'m-d');
grid on; xlabel('Es/N0, дБ'); ylabel('NMSE');
legend('linear','spline','dft','Location','southwest'); title('Этап 3-A: NMSE от SNR');

figure('Name','Этап3-Analyze: пилоты');
subplot(1,2,1); semilogy(npSet, nmseB(:,1),'b-o', npSet, nmseB(:,2),'r-s', npSet, nmseB(:,3),'m-d');
grid on; xlabel('numPilots'); ylabel('NMSE'); legend('linear','spline','dft','Location','northeast');
title('Влияние числа пилотов'); set(gca,'XTick',npSet);

subplot(1,2,2); semilogy(trSet, nmseC(:,1),'b-o', trSet, nmseC(:,2),'r-s', trSet, nmseC(:,3),'m-d');
grid on; xlabel('tauRms (отсч.)'); ylabel('NMSE'); legend('linear','spline','dft','Location','northwest');
title('Влияние селективности'); set(gca,'XTick',trSet);

figure('Name','Этап3-Analyze: FIR длина');
semilogy(LfirSet, nmseD, 'k-o'); grid on;
xlabel('Lfir'); ylabel('NMSE'); title('Этап 3-D: FIR-интерполяция от длины окна');
% Горизонтальная линия - уровень идеальной DFT-интерполяции (sinc).
hold on; yline(nmseA(3, find(snrDb>=10,1,'first')), 'r--', 'DFT(sinc)');
legend('FIR окно Hann', 'DFT(sinc)', 'Location','northeast');

end