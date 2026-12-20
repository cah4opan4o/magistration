function Hest = est_lmmse_svd(H_ls, Rov, pRank, snrLinear, beta)
%EST_LMMSE_SVD  Низкоранговая SVD-аппроксимация LMMSE-оценки канала.
%
%   Hest = est_lmmse_svd(H_ls, Rov, pRank, snrLinear, beta)
%
%   Входы:
%     H_ls     - LS-оценка на оцениваемых поднесущих, размер D x Lsym.
%                Для полного вектора D=N (LS на всех тонах), для
%                pilot-only D=Np (LS на пилотах).
%     Rov      - ковариация канала размером D x D (R_HH для полного
%                вектора, Rpp для pilot-only).
%     pRank    - число сохраняемых ведущих компонент (ранг p <= D).
%     snrLinear- линейное SNR (Es/N0).
%     beta     - константа созвездия beta = E|X|^2 E|X|^{-2} (beta=1 для
%                единичных пилотов, 17/9 для 16-QAM).
%
%   Выход:
%     Hest - низкоранговая LMMSE-оценка, размер D x Lsym.
%
%   Формулы (К2 ур.(24)-(26)):
%         R = U Lambda U^H,   Lambda = diag(lambda_0,...,lambda_{D-1}),
%         lambda_0 >= ... >= lambda_{D-1} >= 0,
%         d_j = lambda_j / (lambda_j + beta/SNR),   j = 0..D-1,
%         U_p = [u_0,...,u_{p-1}],   V_p = U_p diag(d_0,...,d_{p-1}),
%         c_p = U_p^H H_ls,   Hhat(p) = V_p c_p.
%
%   При p = D алгоритм переходит в полную averaged-LMMSE (К2 ур.(21)).
%   Низкий ранг сокращает сложность с O(D^3) на O(2*p*D) на символ и даёт
%   шумоподавление за счёт отсечения малых собственных значений.
%
%   Соответствие источников:
%     - (24): разложение SVD эрмитовой ковариации                   [К2]
%     - (25): веса Винеровского фильтра по собственным значениям    [К2]
%     - (26): рангово-усечённый фильтр                               [К2]
%
%   Пример:
%     Hsvd = est_lmmse_svd(H_ls_full, R_HH, 16, EsN0, 17/9);

% --- Проверки ----------------------------------------------------------
D = size(Rov, 1);
if size(Rov, 2) ~= D
    error('EST_LMMSE_SVD: Rov должна быть квадратной (D x D).');
end
if D ~= size(H_ls, 1)
    error('EST_LMMSE_SVD: число строк H_ls не совпадает с D.');
end
pRank = max(1, min(round(pRank), D));

% --- SVD ковариации (К2 ур.(24)) --------------------------------------
% Сингулярные значения упорядочены по убыванию автоматически.
[U, S, ~] = svd(Rov);
lam = diag(S);                      % D x 1, убывающие неотрицательные

% --- Веса и низкоранговая проекция (К2 ур.(25)-(26)) ------------------
lamW = lam + beta / max(snrLinear, eps);
dWeight = lam ./ lamW;              % d_j

Up = U(:, 1:pRank);                 % D x p
Vp = Up .* dWeight(1:pRank).';      % V_p = U_p diag(d_0,...,d_{p-1})

% Hhat(p) = V_p * (U_p^H * H_ls)
c_p   = Up' * H_ls;                 % p x Lsym
Hest  = Vp * c_p;                   % D x Lsym

end