function Hest = est_cascade_2x1d(Hls_p, pilotIdx, fDnorm, tauRmsNorm, snrLinear, beta, varargin)
%EST_CASCADE_2X1D  Каскадная 2x1D Wiener-фильтрация [дайджест (46), источник К8].
%
%   Hest = est_cascade_2x1d(Hls_p, pilotIdx, fDnorm, tauRmsNorm, snrLinear, beta)
%   Hest = est_cascade_2x1d(..., 'targetIdx', tIdx)
%   Hest = est_cascade_2x1d(..., 'winTime', Wt, 'Lfir', Lfir)
%
%   Входы:
%     Hls_p     - LS-оценки на пилотах, размер numPilots x Lsym.
%     pilotIdx  - 1-базированные индексы пилотных поднесущих (numPilots x 1).
%     fDnorm    - нормированный допплер f_Dmax*T_sym (r_t, Jakes, К3 ур.(47)).
%     tauRmsNorm- нормированная RMS задержка tauRms*Delta_f (r_f, К7 ур.(18)).
%     snrLinear - линейное SNR.
%     beta      - константа созвездия (К2 ур.(21)) для частотного 1D-LMMSE.
%   Опционально (пары 'ключ',значение):
%     'targetIdx' - целевые поднесущие (по умолчанию 1..N).
%     'winTime'   - радиус окна временного 1D-фильтра (по умолчанию 2).
%     'Lfir'      - (зарезервировано) длина фиксированного FIR; для Wiener
%                   не используется (управляется winTime).
%
%   Выход:
%     Hest - каскадная оценка, размер numTarget x Lsym.
%
%   Алгоритм (дайджест (46), источник К8, [OFDM Digest п.3.6]):
%     1-й проход (частота):       z_f = A_f * r_raw  на каждом символе -
%        частотный 1D-LMMSE из пилотов (см. est_lmmse, К7 P6.2).
%     2-й проход (время):         Hhat = w_t^T * z_f  на каждой поднесущей -
%        временной 1D-Wiener с ковариацией r_t[dm]=J0(2*pi*fDnorm*dm) (К3).
%     Задача факторных весов решается как (дайджест (46), источник К8):
%        R_zfzf = A_f * Phi_raw * A_f^H,   R_Ha_zf = theta_a^T * A_f^H,
%        w_t^T R_zfzf = R_Ha_zf.
%     Здесь эквивалентно: после частотного прохода шум сглаживается и
%     применяется временной Wiener с усреднённой регуляризацией N0/Es
%     (подход averaged-форм, адекватный при большой временной выборке).
%
%   Соответствие источников:
%     - (46): каскад 2x1D                                        [К8]
%     - 1D-частотный LMMSE: Rap,Rpp,beta                          [К2/К7]
%     - r_t (Jakes):                                              [К3/К7]
%
%   Пример:
%     Hc  = est_cascade_2x1d(Hp, pilotIdx, fDnorm, tauRms/N, EsN0, 1);
%     Hc  = est_cascade_2x1d(..., 'targetIdx', dataIdx, 'winTime', 3);

% ---------------------------------------------------------------
% Разбор аргументов
% ---------------------------------------------------------------
Np   = numel(pilotIdx);
N    = max([pilotIdx(:); ]);
Lsym = size(Hls_p, 2);

targetIdx = (1:N).';
winTime   = 2;

iArg = 7;
while iArg <= nargin
    switch varargin{iArg-6}
        case 'targetIdx'
            targetIdx = varargin{iArg-6+1}(:);
            iArg = iArg + 2;
        case 'winTime'
            winTime = varargin{iArg-6+1};
            iArg = iArg + 2;
        case 'Lfir'
            iArg = iArg + 2;   % не используется (см. docblock)
        otherwise
            error('EST_CASCADE_2X1D: неизвестная опция %s.', varargin{iArg-6});
    end
end
validateattributes(winTime,{'numeric'},{'scalar','nonnegative','integer'});
assert(Lsym>=2*winTime+1,'Число символов меньше длины окна фильтра.');
Ntar = numel(targetIdx);
N    = max([pilotIdx(:); targetIdx(:)]);   % число поднесущих

lam = 1 / max(snrLinear, eps);          % (N0/Es) для частотного прохода (К2/К7).

% ---------------------------------------------------------------
% 1-й проход: частотная 1D-LMMSE на каждом символе
% ---------------------------------------------------------------
Rf_pp = channel_cov_freq(N, tauRmsNorm, 'idx', pilotIdx);        % Np x Np
Rf_ap = channel_cov_freq(N, tauRmsNorm, 'targetIdx', 1:N, ...
                                          'pilotIdx', pilotIdx); % N x Np
A  = Rf_pp + (beta * lam) * eye(Np);         % (beta/SNR) регуляризация (К2 ур.(21))
Wf = Rf_ap / A;                              % N x Np  (частотные веса)
%  z_f(m) = Wf * Hls_p(:,m)  ->  N x Lsym
Hf = Wf * Hls_p;                             % частотная оценка (все поднесущие)

% ---------------------------------------------------------------
% 2-й проход: временной 1D-Wiener на каждой поднесущей
% ---------------------------------------------------------------
mOff = (-winTime:winTime).';
Nt   = numel(mOff);
Rt   = channel_cov_time(fDnorm, 'idx', mOff);   % Nt x Nt
rt   = besselj(0, 2 * pi * fDnorm * (-mOff));   % Nt x 1 (цель->пилоты, К3 ур.(47))

% Фильтр не зависит от поднесущей (r_t одна для всех k). Регуляризация
% временного прохода - тоже на (N0/Es), т.к. шум в частотной области сглажен
% частотным фильтром; здесь используем averaged-форму действительного шума.
Phit = Rt + lam * eye(Nt);
wt   = Phit \ rt;                             % Nt x 1  (общие временные веса)

% Применение ко всем поднесущим:  Hhat(k, m) = sum_t wt(t) * Hf(k, m+mOff(t)).
Hest = zeros(Ntar, Lsym);
mInt = (winTime+1 : Lsym-winTime).';
for t = 1:Nt
    mp = mInt + mOff(t);
    Hest(:, mInt) = Hest(:, mInt) + wt(t) * Hf(targetIdx, mp);
end

% Края: присваиваем ближайшее внутреннее значение (малая доля кадра).
edgeL = 1:winTime;  edgeR = Lsym-winTime+1 : Lsym;
if ~isempty(edgeL)
    Hest(:, edgeL) = repmat(Hest(:, winTime+1), 1, numel(edgeL));
end
if ~isempty(edgeR)
    Hest(:, edgeR) = repmat(Hest(:, Lsym-winTime), 1, numel(edgeR));
end

end