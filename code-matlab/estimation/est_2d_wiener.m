function Hest = est_2d_wiener(Hls_p, pilotIdx, fDnorm, tauRmsNorm, snrLinear, varargin)
%EST_2D_WIENER  2D-Wiener фильтрация (оценка канала по пилотам) [К8].
%
%   Hest = est_2d_wiener(Hls_p, pilotIdx, fDnorm, tauRmsNorm, snrLinear)
%   Hest = est_2d_wiener(..., 'targetIdx', tIdx)
%   Hest = est_2d_wiener(..., 'winTime', Wt)   (по умолчанию 2)
%
%   Входы:
%     Hls_p     - LS-оценки на пилотах, размер numPilots x Lsym
%                 (см. est_ls_pilot; comb-пилоты на всех символах).
%     pilotIdx  - 1-базированные индексы пилотных поднесущих (numPilots x 1).
%     fDnorm    - нормированный допплер f_Dmax*T_sym (для r_t, К3 ур.(47)).
%     tauRmsNorm- нормированная RMS задержка tauRms*Delta_f (для r_f, К7 ур.(18)).
%     snrLinear - линейное SNR (Es/N0, шумовая регуляризация N0/Es).
%   Опционально (пары 'ключ',значение):
%     'targetIdx' - 1-базированные индексы целевых поднесущих (по умолч. 1..N).
%     'winTime'   - радиус временного окна пилотов (число символов с каждой
%                   стороны; по умолчанию 2).
%     'rho'       - коэффициент Допплера f_Dmax*T_sym уже нормирован в fDnorm;
%                   поле оставлено для API-совместимости, не используется.
%
%   Выход:
%     Hest - 2D-Wiener оценка, размер numTarget x Lsym.
%
%   Формулы (К8, ур.(39)-(45), [OFDM Digest, п.3.6]):
%     Канал WSSUS с сепарабельной ковариацией
%         C_H[dm,dk] = r_t[dm] * r_f[dk],
%         r_t[dm] = J0(2*pi*fDnorm*dm)                      (К3 ур.(47)),
%         r_f[dk] = 1/(1 + j*2*pi*tauRmsNorm*dk)            (К7 ур.(18)).
%     Для каждой целевой позиции a=(m,k) строится (дайджест (43), К8 (6–9)):
%         theta_i      = C_H[m-m_i, k-k_i],                   (цель->пилот)
%         Phi_ij       = C_H[m_i-m_j, k_i-k_j] + (N0/Es)*delta_ij,
%         w_a^T = theta^T * Phi^{-1},    Hhat_a = w_a^T * r.
%     Наблюдения r - LS-оценки пилотов в окне (время x частота). Суммирование
%     идёт по Q = Nt*Np пилотам окна. Окно по времени берётся симметричным
%     радиусом winTime (К8 ур.(45) - выбор окрестности; здесь учитывается
%     ограниченной временной окрестностью).
%
%   Соответствие источников:
%     - (39): модель WSSUS                                      [К8]
%     - (40): сепарабельная ковариация r_t*r_f                  [К8]
%     - (43): Wiener-Hopf уравнения                             [К8]
%     - r_t (Jakes, J0), r_f (эксп. PDP): согласованы с каналом К3/К7.
%
%   Пример:
%     Hwl = est_2d_wiener(Hp, pilotIdx, fDnorm, tauRms/N, EsN0);
%     Hwl = est_2d_wiener(Hp, pilotIdx, fDnorm, tauRms/N, EsN0, ...
%                          'targetIdx', dataIdx, 'winTime', 3);

% ---------------------------------------------------------------
% Разбор аргументов
% ---------------------------------------------------------------
Np   = numel(pilotIdx);
Lsym = size(Hls_p, 2);

% По умолчанию оцениваются все поднесущие 1..N (N = max(pilotIdx)).
targetIdx = (1:max(pilotIdx)).';
winTime   = 2;

iArg = 6;
while iArg <= nargin
    switch varargin{iArg-5}
        case 'targetIdx'
            targetIdx = varargin{iArg-5+1}(:);
            iArg = iArg + 2;
        case 'winTime'
            winTime = varargin{iArg-5+1};
            iArg = iArg + 2;
        case 'rho'
            iArg = iArg + 2;   % не используется, для совместимости
        otherwise
            error('EST_2D_WIENER: неизвестная опция %s.', varargin{iArg-5});
        end
end
validateattributes(winTime,{'numeric'},{'scalar','nonnegative','integer'});
assert(Lsym>=2*winTime+1,'Число символов меньше длины окна фильтра.');
Ntar = numel(targetIdx);
N    = max([pilotIdx(:); targetIdx(:)]);   % число поднесущих (для ковариаций)

lam = 1 / max(snrLinear, eps);          % (N0/Es) в единицах ковариации (дайджест (43), К8 (6–9)).

% ---------------------------------------------------------------
% Геометрия окна пилотов
% ---------------------------------------------------------------
% Comb-пилоты во всех символах на поднесущих pilotIdx. Каждая целевая
% позиция (m,k) использует окно из пилотов:
%   - по времени: символы  m + mOff,  mOff = -winTime..winTime,
%   - по частоте: все Np пилотных поднесущих pilotIdx.
mOff = (-winTime:winTime).';
Nt   = numel(mOff);
Q    = Nt * Np;                        % пилотов в окне

% Внутренние целевые символы (окно целиком внутри кадра).
mInt = (winTime+1 : Lsym-winTime).';

% ---------------------------------------------------------------
% Построение матриц ковариации окна (сепарабельно)
% ---------------------------------------------------------------
% r_f между пилотными поднесущими.
Rf_pp = channel_cov_freq(N, tauRmsNorm, 'idx', pilotIdx);     % Np x Np
% r_f от целевой поднесущей к пилотным (для каждой поднесущей 1..N).
Rf_ap = channel_cov_freq(N, tauRmsNorm, 'targetIdx', targetIdx, ...
                                          'pilotIdx', pilotIdx); % Ntar x Np
% r_t между символами окна.
Rt_tt = channel_cov_time(fDnorm, 'idx', mOff);                % Nt x Nt
% r_t от целевого символа (лаг цель->пилот = -mOff) - вектор значений.
rt    = besselj(0, 2 * pi * fDnorm * (-mOff));                 % Nt x 1 (К3 ур.(47))

% Полная ковариация наблюдений (дайджест (43), К8 (6–9)): Phi = R_t kron R_f + (N0/Es) I.
Phi = kron(Rt_tt, Rf_pp) + lam * eye(Q);

% Решение через Холецкого (Hermitian PD).
[Lc, pg] = chol(Phi, 'lower');
if pg ~= 0
    % Численно не-PD -> решение через "\".
    useChol = false;
else
    useChol = true;
end

% ---------------------------------------------------------------
% theta для цели (m,k):  theta = [ rt(1)*Rf_ap(k,:), rt(2)*Rf_ap(k,:), ... ] (1 x Q)
% Все целевые поднесущие: Tk (Ntar x Q), строки - theta_a.
Tk = zeros(Ntar, Q);                       % цели на строках
for t = 1:Nt
    c0 = (t-1)*Np + 1; c1 = t*Np;
    Tk(:, c0:c1) = rt(t) * Rf_ap;          % Ntar x Np
end

% ---------------------------------------------------------------
% Применение весов ко всем внутренним символам (векторизованно)
% ---------------------------------------------------------------
% Для целей a=(m,k): Hhat_a = theta_a^T * Phi^{-1} * r_a,  (K8 ур.(43))
% где r_a - вектор пилотов окна (Q x 1) для символа m. Соберём Q x nInt
% матрицу пилотов окна rQ и вычислим
%     Hest(mInt) = Tk * (Phi \ rQ)   (Ntar x nInt).
% (Избегаем транспонирования весов: Wk.' = Tk*Phi^{-T} не равен
%  Tk*Phi^{-1} для комплексной эрмитовой Phi.)
rQ = zeros(Q, numel(mInt));
for t = 1:Nt
    c0 = (t-1)*Np + 1; c1 = t*Np;
    rQ(c0:c1, :) = Hls_p(:, mInt + mOff(t));   % пилоты символа m+mOff(t)
end

if useChol
    G = Lc' \ (Lc \ rQ);    % Phi^{-1} rQ = Lc^{-H} Lc^{-1} rQ,  Q x nInt
else
    G = Phi \ rQ;
end
Hest = zeros(Ntar, Lsym);
Hest(:, mInt) = Tk * G;                         % Ntar x nInt

% Обработка краевых символов (окно усечено) - присваиваем оценку ближайшего
% внутреннего (краевые 2*winTime символов составляют малую долю кадра).
edgeL = 1:winTime;
edgeR = Lsym-winTime+1 : Lsym;
if ~isempty(edgeL)
    Hest(:, edgeL) = repmat(Hest(:, winTime+1), 1, numel(edgeL));
end
if ~isempty(edgeR)
    Hest(:, edgeR) = repmat(Hest(:, Lsym-winTime), 1, numel(edgeR));
end

% Выход только для целевых поднесущих (строки Hest = Ntar).
end