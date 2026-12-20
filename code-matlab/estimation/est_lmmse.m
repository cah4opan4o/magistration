function Hest = est_lmmse(Hls_p, pilotIdx, targetIdx, tauRmsNorm, snrLinear, beta)
%EST_LMMSE  LMMSE-оценка канала на целевых поднесущих (comb/full).
%
%   Hest = est_lmmse(Hls_p, pilotIdx, targetIdx, tauRmsNorm, snrLinear, beta)
%
%   Входы:
%     Hls_p     - LS-оценка на пилотных поднесущих, размер numPilots x Lsym
%                 (см. est_ls_pilot).
%     pilotIdx  - 1-базированные индексы пилотов (numPilots x 1).
%     targetIdx - 1-базированные индексы оцениваемых (целевых) поднесущих
%                 (numTarget x 1). Для полной LMMSE на всех тонах берётся
%                 (1:N).'
%     tauRmsNorm- нормированная RMS задержка (tauRms_отсч/N или tauRms*Delta_f)
%                 для ковариации r_f (К7 ур.(18)).
%     snrLinear - линейное значение SNR (Es/N0 в линейном масштабе).
%     beta      - константа созвездия beta = E|X|^2 * E|X|^{-2}
%                 (для единичных пилотов |Xp|=1 имеем beta=1; для 16-QAM
%                 beta=17/9). Используется в averaged-форме (К2 ур.(21)).
%
%   Выход:
%     Hest - LMMSE-оценка на целевых поднесущих, размер numTarget x Lsym.
%
%   Формулы:
%     Comb-LMMSE (К7 Program 6.2, К2 ур.(22)-(23)):
%         [Rpp]_ij  = r_f[ p_i - p_j ],      (numPilots x numPilots)
%         [Rap]_ij  = r_f[ a_i - p_j ],      (numTarget x numPilots)
%         Hhat_act  = Rap * (Rpp + (beta/SNR)*I)^{-1} * Hhat_LS_p.
%     Полная averaged-LMMSE (К2 ур.(20)-(21)): та же структура при
%         targetIdx = pilotIdx = (1:N).', тогда Rap = R_HH, Rpp = R_HH.
%
%   Примечание:
%     Шум в частотной области белый, дисперсия sigma_W^2 = 1/SNR (Es=1).
%     Для пилотов единичного модуля Dp = sigma_W^2 * I = (beta/SNR)*I
%     (averaged-форма (21)). Решение линейной системы выполняется оператором
%     "\" без явного обращения матрицы.
%
%   Соответствие источников:
%     - (18): r_f[d] = (1+j*2*pi*tauRms*d*Delta_f)^{-1}          [К7]
%     - (20)-(21): averaged LMMSE                                   [К2]
%     - (22)-(23): comb-LMMSE Rap, Rpp, Dp                          [К2]
%
%   Пример:
%     Hls_p = est_ls_pilot(Y, Xp, pilotIdx);
%     Hlm   = est_lmmse(Hls_p, pilotIdx, dataIdx, tauRms/N, EsN0, 1);
%     Hfull = est_lmmse(Y./X, (1:N)', (1:N)', tauRms/N, EsN0, 17/9);

% --- Ковариации (К7 ур.(18), К2 ур.(22)) ------------------------------
% Параметр N функции channel_cov_freq используется только для валидации и
% не влияет на результат при заданных idx/targetIdx, поэтому берём достаточный.
Nff     = max([pilotIdx(:); targetIdx(:)]);
Rpp     = channel_cov_freq(Nff, tauRmsNorm, 'idx', pilotIdx);
Rap     = channel_cov_freq(Nff, tauRmsNorm, 'targetIdx', targetIdx, 'pilotIdx', pilotIdx);

% --- Регуляризация шума: (beta/SNR)*I (К2 ур.(21), К7 P6.2) ------------
lam = beta / max(snrLinear, eps);   % (beta/SNR)
% Избегаем переопределения требуемой размерности в channel_cov_freq:
% строки Rpp построены по pilotIdx (одинаковые над- и под- индексы).
% Число строк Rpp должно равняться числу пилотов Hls_p.

% Решение линейной системы (без явного вычисления обратной матрицы):
%   (Rpp + (beta/SNR) I) * W = Hls_p   => W = (Rpp+lam*I) \ Hls_p
% затем    Hest = Rap * W.
A  = Rpp + lam * eye(size(Rpp, 1));
W  = A \ Hls_p;             % numPilots x Lsym
Hest = Rap * W;             % numTarget x Lsym

end