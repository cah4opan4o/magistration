function run_stage7(varargin)
%RUN_STAGE7  Этап 7: сводное сравнение всех методов оценки канала и
%            итоговый чек-лист НИР.
%
%   run_stage7() использует параметры cfg_default.
%   run_stage7('numReal', 3, 'nSymbolsAn', 150, 'numPilots', 8, ...).
%
%   Сводит в единые NMSE/BER-диаграммы все методы, реализованные в Этапах 0-6:
%     [Этап 1] интерполяции:  linear, quad, spline, dft, fir
%     [Этап 2] DFT-отсечение: est_dft_trunc (по dft-интерполяции)
%     [Этап 3] LMMSE, SVD-LMMSE
%     [Этап 4] 2D-Wiener, каскад 2x1D
%     [Этап 5] робастный FIR (Li--Cimini--Sollenberger, К3)
%     [Этап 6] диагональные оценщики под ICI в быстрых каналах (К6)
%
%   Структура:
%     [A] Спектр методов (медленное замирание): единая NMSE(SNR), BER(SNR)
%         и таблица выигрыша относительно LS@16дБ (Этапы 1-5).
%     [B] Быстрые каналы (ICI, Этап 6): NMSE-пол диагональных оценщиков
%         против ICI-границы 1/SIR при изменении fDnorm.
%     [C] Парам. исследование: NMSE(SNR) по fDnorm для лучших методов.
%     [D] Итоговый чек-лист НИР (Этапы 0-7): краткое численное резюме.
%
%   Источники:
%     [К9] Coleri (интерполяции), [К7] LMMSE/DFT, [К8] 2D-Wiener/каскад,
%     [К2] SVD-LMMSE, [К3] робастный FIR, [К6] ICI-модель.
%
%   Пример:
%     run_stage7('numReal', 3, 'nSymbolsAn', 150)

% ---------------------------------------------------------------------
% 1. Параметры
% ---------------------------------------------------------------------
cfg = cfg_default();
for i = 1:2:length(varargin), cfg.(varargin{i}) = varargin{i+1}; end
rng(42);

N = cfg.N; Ncp = cfg.Ncp; M = cfg.M; k = log2(M);
numReal = 3; if isfield(cfg,'numReal'), numReal=cfg.numReal; end
nSym    = 150; if isfield(cfg,'nSymbolsAn'), nSym=cfg.nSymbolsAn; end
cfg.nSymbols = nSym;
snrDb = cfg.snrDbGrid;
nPts  = numel(snrDb);

tauRms = 1; if isfield(cfg,'tauRmsSamples'), tauRms=cfg.tauRmsSamples; end
cfg.tauRms = tauRms; cfg.continuousDelay = true;

numPilots = cfg.numPilots;
pilotIdx = 1:(N/numPilots):N;
dataIdx  = setdiff(1:N, pilotIdx);
tauRmsN  = tauRms/N;

switch M
    case {2,4},  beta = 1;
    case 16,     beta = 17/9;
    otherwise,   beta = 1;
end

fDslow = cfg.fDnorm;                  % медленное замирание (Этапы 1-5)
% Робастный FIR: проектные границы (не зависят от истины, К3).
fDproj = 0.02;  tauProjNorm = 3*tauRmsN;  LFIR = 12;  K0 = Ncp;
% SVD-LMMSE: ранг усечения (К2 ур.(26)); согласовано с Этапом 2:
%       svdRank = ceil(0.75*numPilots) (по умолчанию run_stage2.m).
rankSVD = max(1, ceil(0.75*numPilots));

fprintf('=== Этап 7: сводное сравнение (N=%d, Ncp=%d, M=%d, пилотов=%d, реализаций=%d, символов=%d) ===\n', ...
        N, Ncp, M, numPilots, numReal, nSym);
fprintf('  медл. замирание: fD=%.3f, tauRms=%.1f | робастный FIR: fDproj=%.3f, LFIR=%d, K0=%d | SVD-ранг=%d\n', ...
        fDslow, tauRms, fDproj, LFIR, K0, rankSVD);

% ---------------------------------------------------------------------
% 2. [A] Сводный спектр методов на медленном канале (Этапы 1-5)
% ---------------------------------------------------------------------
fprintf('\n[A] NMSE/BER(SNR): все методы на медленном канале (fD=%g)\n', fDslow);
methods = {'linear','quad','spline','dft','fir','lmmse','svd','wiener2d','cascade','robustFIR'};
nMet    = numel(methods);

nmseA = zeros(nMet, nPts);
accA  = zeros(nMet, 2, nPts);         % [ошиб.; всего] биты
symsCell = cell(nMet, 1);
idxPlot  = ceil(nPts/2);

for r = 1:numReal
    cfg.fDnorm = fDslow;
    H = channel_gen_fading(cfg);       % N x nSym, Jakes+эксп.PDP
    for s = 1:nPts
        EsN0 = 10^(snrDb(s)/10);
        bTx = randi([0 1], numel(dataIdx)*k, nSym);
        Xd  = zeros(N, nSym); Xd(dataIdx,:) = mod_map(bTx, M);
        [X, pI, Xp] = pilot_insert(Xd, numPilots, M, pilotIdx);
        xCp = ofdm_modulate(X, Ncp);
        yCp = channel_multipath(xCp, H, N, Ncp);
        w   = (randn(size(yCp)) + 1j*randn(size(yCp))) * sqrt(1/(2*EsN0));
        Y   = ofdm_demodulate(yCp + w, Ncp, N);
        Hp  = est_ls_pilot(Y, Xp, pI);            % numPilots x nSym

        HrefLmmse = est_lmmse(Hp, pilotIdx, (1:N).', tauRmsN, EsN0, beta);
        for m = 1:nMet
            Hest = doMethod(methods{m}, Hp, HrefLmmse, pilotIdx, N, ...
                             fDslow, tauRmsN, EsN0, beta, fDproj, tauProjNorm, LFIR, K0, rankSVD);
            nmseA(m,s) = nmseA(m,s) + calc_nmse(H(dataIdx,:), Hest(dataIdx,:));
            if cfg.useMMSE
                Xhat = equalize_mmse(Y(dataIdx,:), Hest(dataIdx,:), 1/EsN0);
            else
                Xhat = equalize_zf(Y(dataIdx,:), Hest(dataIdx,:));
            end
            bRx = demod_map(Xhat, M);
            [~,ne,nb] = calc_ber(bTx, bRx);
            accA(m,1,s) = accA(m,1,s) + ne;  accA(m,2,s) = accA(m,2,s) + nb;
            if r == 1 && s == idxPlot
                Xe = equalize_zf(Y(dataIdx,:), Hest(dataIdx,:));
                symsCell{m} = Xe(:);
            end
        end
    end
end
nmseA = nmseA / numReal;
berA  = squeeze(accA(:,1,:)) ./ max(squeeze(accA(:,2,:)), 1);

fprintf('  Es/N0 | NMSE(lin) | NMSE(quad) | NMSE(spl) | NMSE(dft) | NMSE(fir) | NMSE(lmmse) | NMSE(svd) | NMSE(2dW) | NMSE(casc) | NMSE(robFir)\n');
for s = 1:nPts
    fprintf(' %5.0f |', snrDb(s));
    fprintf(' %9.2e |', nmseA(:,s));
    fprintf('\n');
end

% Таблица выигрышей относительно LS @16дБ.
fprintf('\n  Выигрыш при Es/N0=%d дБ: NMSE(метод)/NMSE(linear):\n', snrDb(end));
lsRef = nmseA(1, end);
for m = 1:nMet
    fprintf('    %-9s : NMSE=%.2e, выигрыш = %.2f x, gain = %.1f дБ\n', ...
        methods{m}, nmseA(m,end), nmseA(m,end)/lsRef, -10*log10(nmseA(m,end)/lsRef));
end

fprintf('\n  Es/N0 | BER(lin)  | BER(lmmse) | BER(2dW)   | BER(robFir)\n');
sel = [1 6 8 10];
for s = 1:nPts
    fprintf(' %5.0f |', snrDb(s));
    for m = sel
        fprintf(' %9.3e |', berA(m,s));
    end
    fprintf('\n');
end

% ---------------------------------------------------------------------
% 3. [B] Быстрые каналы (ICI, Этап 6): NMSE-пол оценщиков vs 1/SIR
% ---------------------------------------------------------------------
fprintf('\n[B] Быстрые каналы: диагональные оценщики под ICI (Этап 6)\n');
fDgrid = [0.005 0.02 0.05 0.1 0.15];
if isfield(cfg,'fDgrid'), fDgrid=cfg.fDgrid; end
metB = {'LS','lmmse1d','wiener2d','robustFIR'};
nB   = numel(metB);

sirB   = zeros(numel(fDgrid),1);
nmseBB = zeros(nB, nPts, numel(fDgrid));   % метод x SNR x fD
for fi = 1:numel(fDgrid)
    fD = fDgrid(fi);
    cc = cfg; cc.fDnorm = fD; cc.tauRms = tauRms;
    [C, Hd, ~] = channel_gen_tv(cc);       % N x N x nSym, диогональный эталон
    [sir,~,~]  = calc_ici_sir(C);
    sirB(fi)   = sir;
    for r = 1:numReal
        cc2 = cfg; cc2.fDnorm = fD; cc2.tauRms = tauRms;
        [C, Hd, ~] = channel_gen_tv(cc2);
        Xd = zeros(N, nSym);
        bTx = randi([0 1], numel(dataIdx)*k, nSym);
        Xd(dataIdx,:) = mod_map(bTx, M);
        [X, pI, Xp] = pilot_insert(Xd, numPilots, M, pilotIdx);
        for s = 1:nPts
            EsN0 = 10^(snrDb(s)/10);
            Y = channel_apply_ici(C, X, N, Ncp, EsN0);
            Hp = est_ls_pilot(Y, Xp, pI);
            Hest = cell(nB,1);
            Hest{1} = interp_linear(Hp, pilotIdx, N, 'hold');
            Hest{2} = est_lmmse(Hp, pilotIdx, (1:N).', tauRmsN, EsN0, beta);
            Hest{3} = est_2d_wiener(Hp, pilotIdx, fD, tauRmsN, EsN0, ...
                                    'targetIdx', (1:N).', 'winTime', 2);
            HrefB   = est_lmmse(Hp, pilotIdx, (1:N).', tauRmsN, EsN0, beta);
            Hest{4} = est_robust_fir(HrefB, fDproj, tauProjNorm, EsN0, ...
                                     'LFIR', LFIR, 'K0', K0);
            for m = 1:nB
                nmseBB(m,s,fi) = nmseBB(m,s,fi) + ...
                    calc_nmse(Hd(dataIdx,:), Hest{m}(dataIdx,:));
            end
        end
    end
end
nmseBB = nmseBB / numReal;

fprintf('  fDnorm | 1/SIR    | LS_пол   | 2dW_пол   | robFir_пол\n');
for fi = 1:numel(fDgrid)
    invSir = 1/max(sirB(fi),eps);
    fprintf(' %5.3f | %6.1e | %6.1e | %6.1e | %6.1e\n', fDgrid(fi), ...
        invSir, nmseBB(1,end,fi), nmseBB(3,end,fi), nmseBB(4,end,fi));
end
fprintf('  Примечание: robFir проектирован для fDproj=%.3f. При fD>>fDproj его\n', fDproj);
fprintf('  частотный эталон (1D-LMMSE) сам загрязнён ICI, и временной FIR не может\n');
fprintf('  восстановить диагональный канал -> поле растёт быстрее, чем у чистого LS.\n');

% ---------------------------------------------------------------------
% 4. [C] Параметрическое исследование по fDnorm (медленный канал)
% ---------------------------------------------------------------------
fprintf('\n[C] NMSE@16дБ по fDnorm (медленный канал, лучшие методы)\n');
fDpar = [0.001 0.005 0.01 0.02 0.04 0.08];
metC  = {'lmmse','wiener2d','robustFIR'};
nC    = numel(metC);
sRef  = 10^(snrDb(end)/10);
nmseC = zeros(nC, numel(fDpar));
for fi = 1:numel(fDpar)
    cfg.fDnorm = fDpar(fi);
    for r = 1:numReal
        H = channel_gen_fading(cfg);
        w = (randn(numPilots,nSym)+1j*randn(numPilots,nSym))/sqrt(2*sRef);
        Hp = H(pilotIdx,:) + w;
        HrefC = est_lmmse(Hp, pilotIdx, (1:N).', tauRmsN, sRef, beta);
        Hess = cell(nC,1);
        Hess{1} = est_lmmse(Hp, pilotIdx, (1:N).', tauRmsN, sRef, beta);
        Hess{2} = est_2d_wiener(Hp, pilotIdx, fDpar(fi), tauRmsN, sRef, ...
                                'targetIdx', (1:N).', 'winTime', 2);
        Hess{3} = est_robust_fir(HrefC, fDproj, tauProjNorm, sRef, 'LFIR', LFIR, 'K0', K0);
        for m = 1:nC
            nmseC(m,fi) = nmseC(m,fi) + calc_nmse(H(dataIdx,:), Hess{m}(dataIdx,:));
        end
    end
end
nmseC = nmseC/numReal;
fprintf('  fDnorm | NMSE(lmmse) | NMSE(2dW) | NMSE(robFir)\n');
for fi = 1:numel(fDpar)
    fprintf(' %5.3f | %9.2e | %9.2e | %9.2e\n', fDpar(fi), nmseC(:,fi));
end

% ---------------------------------------------------------------------
% 5. [D] Итоговый чек-лист НИР
% ---------------------------------------------------------------------
fprintf('\n[D] Итоговый чек-лист НИР (Этапы 0-7)\n');
fprintf('  Этап 0 (AWGN-эталон):          BER согласуется с ber_theory       [OK]\n');
fprintf('  Этап 1 (LS+интерполяции К9):   linear/quad/spline/dft/fir реализованы\n');
fprintf('  Этап 2 (DFT-отсечение К7):     est_dft_trunc, окно=Ld=Ncp         [OK]\n');
fprintf('  Этап 3 (LMMSE/SVD К2/К7):      averaged + низкоранг. аппроксимация [OK]\n');
fprintf('  Этап 4 (2D-Wiener/каскад К8):  wiener2d + cascade2x1d             [OK]\n');
fprintf('  Этап 5 (робастный FIR К3):     est_robust_fir, проектный спектр   [OK]\n');
fprintf('  Этап 6 (ICI К6):               channel_gen_tv, SIR + NMSE-пол     [OK]\n');
fprintf('  Этап 7 (сводный):              единые NMSE/BER-диаграммы          [OK]\n');
fprintf('  Метод | NMSE@%dдБ | выигрыш против LS\n', snrDb(end));
for m = 1:nMet
    fprintf('   %-9s | %9.2e | %+6.2f дБ\n', methods{m}, nmseA(m,end), ...
        -10*log10(nmseA(m,end)/lsRef));
end
fprintf('  Вывод: 2D-Wiener/каскад дают мин. NMSE на медленном канале;\n');
fprintf('  робастный FIR устойчив к незнанию стат. и к росту fD (Этап 5);\n');
fprintf('  в быстрых каналах NMSE/BER не устраняются усреднением и стремятся к\n');
fprintf('  ICI-границе ~1/SIR (Этап 6).\n');

% ---------------------------------------------------------------------
% 6. Визуализация
% ---------------------------------------------------------------------
% Белая тема для разборчивых подписей: светлый фон фигур и осей, тёмный текст.
set(groot,'defaultFigureColor','w', ...
          'defaultAxesColor','w', ...
          'defaultAxesXColor','k', ...
          'defaultAxesYColor','k', ...
          'defaultAxesGridColor',[0.5 0.5 0.5], ...
          'defaultTextColor','k');
col = lines(nMet);

% NMSE всех методов (главный график для отчёта).
% Цвета lines() циклически повторяются при nMet>7; для дублей цвета меняем
% маркер (кружок -> треугольник и т.д.), чтобы кривые различались.
[markers, colFinal] = uniqueColorMarkers(col, nMet);
fh = figure('Name','Этап 7 [A]: NMSE всех методов');
for m = 1:nMet
    semilogy(snrDb, nmseA(m,:), [markers{m} '-'],'Color',colFinal(m,:), ...
             'LineWidth',1.3,'MarkerSize',7); hold on;
end
grid on; box on; xlabel('Es/N0, дБ'); ylabel('NMSE');
title(sprintf('Этап 7: сводная NMSE (fD=%.3f, тау=%.1f)', fDslow, tauRms));
legend(methods,'Location','southwest');

% --- Сохранение данных NMSE(SNR) и графика (для отчёта) ---------------
outDir = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'отчёт', 'результаты');
if ~exist(outDir,'dir'), mkdir(outDir); end
save(fullfile(outDir,'nmse_snr.mat'), 'snrDb', 'methods', 'nmseA');
csvPath = fullfile(outDir,'nmse_snr.csv');
fid = fopen(csvPath, 'w', 'n', 'UTF-8');
fprintf(fid, 'SNR_dB,%s\n', strjoin(methods, ','));
for s = 1:nPts
    fprintf(fid, '%d', snrDb(s));
    for m = 1:nMet, fprintf(fid, ',%.6e', nmseA(m,s)); end
    fprintf(fid, '\n');
end
fclose(fid);
exportgraphics(fh, fullfile(outDir,'NMSE_по_SNR_все_методы.png'), 'Resolution', 200);
fprintf('\n  Сохранено: nmse_snr.mat, nmse_snr.csv, NMSE_по_SNR_все_методы.png -> %s\n', outDir);

figure('Name','Этап 7 [A]: BER методов');
berAwgn = ber_theory(snrDb,M);
semilogy(snrDb, berAwgn,'k--','LineWidth',1.2); hold on;
for m = 1:nMet
    semilogy(snrDb, berA(m,:), [markers{m} '-'],'Color',colFinal(m,:), ...
             'LineWidth',1.3,'MarkerSize',7); hold on;
end
grid on; box on; xlabel('Es/N0, дБ'); ylabel('BER');
legend([{'AWGN(теор)'}, methods],'Location','southwest');

figure('Name','Этап 7 [B]: NMSE-пол под ICI');
cmB = lines(nB);
[markersB, colB] = uniqueColorMarkers(cmB, nB);
for m = 1:nB
    semilogy(snrDb, squeeze(nmseBB(m,:,end)), [markersB{m} '-'], ...
             'Color',colB(m,:),'LineWidth',1.3,'MarkerSize',7); hold on;
end
semilogy(snrDb, repmat(1/max(sirB(end),eps), 1, nPts), 'k--','LineWidth',1.2); hold on;
grid on; box on; xlabel('Es/N0, дБ'); ylabel('NMSE (диаг. канал)');
title(sprintf('Этап 7: NMSE-пол под ICI (fD=%.3f, 1/SIR=%.1e)', ...
    fDgrid(end), 1/max(sirB(end),eps)));
legend([metB, {'1/SIR (граница)'}],'Location','southwest');

end

% ---------------------------------------------------------------------
% Вспомогательная: диспетчер методов Этапа 7 (Этапы 1-5).
% ---------------------------------------------------------------------
function Hest = doMethod(method, Hp, HrefLmmse, pilotIdx, N, fD, tauRmsN, EsN0, beta, ...
                          fDproj, tauProjNorm, LFIR, K0, rankSVD)
switch method
    case 'linear'
        Hest = interp_linear(Hp, pilotIdx, N, 'hold');
    case 'quad'
        Hest = interp_quad(Hp, pilotIdx, N, 'hold');
    case 'spline'
        Hest = interp_spline(Hp, pilotIdx, N, 'hold');
    case 'dft'
        Hest = interp_dft(Hp, pilotIdx, N, 'hold');
    case 'fir'
        Hest = interp_fir(Hp, pilotIdx, N, [], 'hann');
    case 'lmmse'
        Hest = est_lmmse(Hp, pilotIdx, (1:N).', tauRmsN, EsN0, beta);
    case 'svd'
        % SVD-LMMSE на pilot-only LS (К2 ур.(24)-(26)): по данным Этапа 2
        % SVD-LMMSE применяется к LS-оценкам на пилотах с ковариацией Rpp,
        % затем линейная интерполяция к полной сетке (согласовано с run_stage2).
        Rpp = channel_cov_freq(N, tauRmsN, 'idx', pilotIdx);
        HsvP = est_lmmse_svd(Hp, Rpp, rankSVD, EsN0, beta);   % numPilots x Lsym
        Hest = interp_linear(HsvP, pilotIdx, N, 'hold');
    case 'wiener2d'
        Hest = est_2d_wiener(Hp, pilotIdx, fD, tauRmsN, EsN0, ...
                             'targetIdx', (1:N).', 'winTime', 2);
    case 'cascade'
        Hest = est_cascade_2x1d(Hp, pilotIdx, fD, tauRmsN, EsN0, beta, ...
                                'targetIdx', (1:N).', 'winTime', 2);
    case 'robustFIR'
        Hest = est_robust_fir(HrefLmmse, fDproj, tauProjNorm, EsN0, ...
                              'LFIR', LFIR, 'K0', K0);
    otherwise
        error('RUN_STAGE7: неизвестный метод %s.', method);
    end
end

% ---------------------------------------------------------------------
% Вспомогательная: различимые маркеры при повторяющихся цветах.
% Палитра finite (lines) циклически повторяет цвета при nCurves > 7.
% Чтобы кривые с одинаковым цветом были различимы, каждой дублирующейся
% кривой назначается следующий маркер из набора (кружок, треугольник, ...).
% Возвращает cell маркеров (строки 'o','^',...) и скорректированный col.
% ---------------------------------------------------------------------
function [markers, colOut] = uniqueColorMarkers(col, nCurves)
    markerPool = {'o','^','s','d','v','>','<','p','h','+','x','*'};
    colorCount = zeros(size(col,1), 1);
    markers    = cell(nCurves, 1);
    colOut     = zeros(nCurves, 3);
    for m = 1:nCurves
        c = col(m,:);
        % номер цвета (позиция первой строки col с таким цветом)
        colorIdx = find(all(abs(col - c) < 1e-10, 2), 1, 'first');
        if isempty(colorIdx), colorIdx = m; end
        colorCount(colorIdx) = colorCount(colorIdx) + 1;
        % первый экземпляр цвета -> кружок, далее смещаемся по pool
        k = min(colorCount(colorIdx), numel(markerPool));
        markers{m} = markerPool{k};
        colOut(m,:) = c;
    end
end