function [nmse, num, den] = calc_nmse(Htrue, Hest, omega)
%CALC_NMSE  Нормированная среднеквадратичная ошибка оценки канала (NMSE).
%
%   [nmse, num, den] = calc_nmse(Htrue, Hest, omega)
%
%   Входы:
%     Htrue - истинный отклик канала, размер N x Lsym.
%     Hest  - оценённый отклик канала той же размерности.
%     omega - (необязательно) маска логических индексов набора RE для
%             усреднения. По умолчанию используются все элементы.
%
%   Выходы:
%     nmse - нормированная ошибка: sum|Hest-Htrue|^2 / sum|Htrue|^2.
%     num  - числитель NMSE.
%     den  - знаменатель NMSE.
%
%   Метрика из плана сравнения (OFDM_Channel_Estimation_Digest_EN, ур.(54)):
%     NMSE   = sum_b sum_{u in Omega} |Hhat_b(u)-H_b(u)|^2
%              / sum_b sum_{u in Omega} |H_b(u)|^2,
%     NMSEdB = 10*log10(NMSE).
%
%   Соответствие формул из методического документа:
%     - NMSE (54), b - прогон, Omega - набор RE.
%
%   Замечание:
%     При заметном ICI знаменатель и ошибка должны использовать
%     диагональный отклик C_m[k,k] (см. К6), а BER измерять по полному
%     принятому сигналу. Здесь усредняется по выбранному набору Omega.
%
%   Пример:
%     nm = calc_nmse(H, Hest);

if nargin < 3 || isempty(omega)
    omega = true(size(Htrue));
end

e  = Hest(omega) - Htrue(omega);
num = sum(abs(e).^2, 'all');
den = sum(abs(Htrue(omega)).^2, 'all');

if den == 0
    nmse = NaN;
else
    nmse = num / den;
end

end