function Hls = est_ls_pilot(Y, Xp, pilotIdx)
%EST_LS_PILOT  LS-оценка канала на пилотных позициях.
%
%   Hls = est_ls_pilot(Y, Xp, pilotIdx)
%
%   Входы:
%     Y        - принятый сигнал в частотной области, N x Lsym.
%     Xp       - известные пилотные значения (numPilots x 1), единичного модуля.
%     pilotIdx - 1-базированный вектор позиций пилотов (numPilots x 1).
%
%   Выход:
%     Hls - LS-оценка на пилотных поднесущих, размер numPilots x Lsym.
%
%   Формула (К7 ур.(14)):
%     Hhat_LS[k] = Y[k] / X[k],  (m,k) in P,  X[k] != 0.
%   Это минимизирует ||Y_p - X_p u||^2 (К7 ур.(13)).
%
%   Соответствие формул из OFDM_Channel_Estimation_Digest_EN.txt:
%     - LS (14): Hhat_LS[k] = Y[k]/X[k] на пилотах                 [К7].
%
%   Замечание о шуме:
%     При белом шуме MSE LS на пилоте = sigma_W^2/|X[k]|^2 (ур.(15)), при
%     |Xp|=1 равно sigma_W^2. Это даст статистический пол LH в оценки.
%
%   Пример:
%     Hp = est_ls_pilot(Y, Xp, pilotIdx);

% Извлечение принятых пилотов и деление на известные значения.
Yp = Y(pilotIdx, :);
Hls = Yp ./ Xp;      % Xp - столбец, расширяется по столбцам Yp

end