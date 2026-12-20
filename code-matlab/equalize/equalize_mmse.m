function xEst = equalize_mmse(Y, Hest, noiseVar)
%EQUALIZE_MMSE  Эквалайзинг по критерию минимума СКО (MMSE), SISO.
%
%   xEst = equalize_mmse(Y, Hest, noiseVar)
%
%   Входы:
%     Y        - принятый сигнал в частотной области, N x Lsym.
%     Hest     - оценка отклика канала той же размерности.
%     noiseVar - дисперсия шума в частотной области (может быть скаляром,
%                вектором по тонам N x 1 или матрицей N x 1).
%
%   Выход:
%     xEst - оценка переданных символов: xEst = W*Y.
%
%   Формула (МIMO-общая, К7 ур.(56); здесь SISO-частный случай, Nt=1):
%     W_MMSE = (H^H H + sigma2 W I)^{-1} H^H ,
%     xEst   = W_MMSE * Y.
%   Для SISO это сводится к
%     xEst[k] = conj(H[k]) Y[k] / ( |H[k]|^2 + sigma2[k] ).
%
%   Соответствие источников:
%     - (56): WMMSE=(H^H H + sigma2 W I)^{-1} H^H, [К7, §11.1; Cho 2010].
%     - белый шум, единичная мощность потока (unit stream power).
%
%   Замечание:
%     При sigma2 -> 0 MMSE вырождается в ZF. MMSE уменьшает шумовое
%     усиление в слабых тонах за счёт регуляризации sigma2.
%
%   Предполагаемая дисперсия шума:
%     В унитарном конвейере ofdm_modulate/ofdm_demodulate дисперсия шума
%     в частотной области равна дисперсии во временной (шум белый).
%     Скаляр noiseVar соответствует среднему по тонам случаю.
%
%   Пример:
%     x = equalize_mmse(Y, Hest, sigma2);

% Приведение шумового параметра к размеру Hest.
if isscalar(noiseVar)
    sn = noiseVar * ones(size(Hest));   % единая дисперсия на тон
elseif size(noiseVar, 1) == size(Hest, 1) && size(noiseVar, 2) == 1
    sn = repmat(noiseVar, 1, size(Hest, 2));
else
    sn = noiseVar;
end

% SISO-MMSE на тон: W = conj(H) / (|H|^2 + sigma2).
den = abs(Hest).^2 + sn;
xEst = (conj(Hest) .* Y) ./ den;

end