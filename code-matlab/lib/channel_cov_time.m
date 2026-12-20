function R = channel_cov_time(fDnorm, varargin)
%CHANNEL_COV_TIME  Временная ковариация канала (Jakes, К3 ур.(47)).
%
%   R = channel_cov_time(fDnorm)
%   R = channel_cov_time(fDnorm, 'idx', idx)
%   R = channel_cov_time(fDnorm, 'pilotIdx', pIdx, 'targetIdx', aIdx)
%
%   Входы:
%     fDnorm    - нормированный допплер f_Dmax*T_sym (0 <= fDnorm < 0.5).
%                 Согласован с channel_gen_fading (поле cfg.fDnorm).
%   Опционально (аналогично channel_cov_freq):
%     'idx'       - вектор индексов символов (1..L), для которых строится
%                   квадратная подковариация.
%     'pilotIdx'  - индексы пилотных символов (столбцы R_ep).
%     'targetIdx' - индексы целевых (оцениваемых) символов (строки R_ep).
%
%   Выход:
%     R - матрица корреляции размера K x K (при 'idx') либо
%         numel(targetIdx) x numel(pilotIdx) (при pilot/target парах).
%
%   Модель временной корреляции (К3 ур.(47), К7 ур.(18)):
%         r_t[dm] = J0(2*pi*fDnorm*dm),
%   где dm - разность номеров OFDM-символов, fDnorm = f_Dmax*T_sym.
%   Это автокорреляция Jakes-процесса, которым генерируются коэффициенты
%   лучей в channel_gen_fading (см. gen_jakes_process). Именно поэтому
%   ковариационная LMMSE-модель совпадает с реальным каналом.
%
%   Соответствие источников:
%     - (47): r_t[dm] = J0(2*pi*f_Dmax*T_sym*dm)                [К3]
%     - (18): временная корреляция лучей                         [К7]
%   Противопоставление с [К8] ур.(40): у Höher используются равномерные
%   допплеровский/задержковый спектры -> r_t = si(2*pi*fD*T*dm). Для нашего
%   канала (Jakes) правильной является J0-модель (как у Li--Cimini [К3]).
%
%   Пример:
%     Rtt  = channel_cov_time(fDnorm, 'idx', 1:50);
%     Rep  = channel_cov_time(fDnorm, 'targetIdx', mTgt, 'pilotIdx', mPil);

% ---------------------------------------------------------------
% Разбор аргументов
% ---------------------------------------------------------------
p = inputParser;
addRequired(p, 'fDnorm', @(x) isscalar(x) && x >= 0);
addParameter(p, 'idx',      [], @(x) isempty(x) || isvector(x));
addParameter(p, 'pilotIdx', [], @(x) isempty(x) || isvector(x));
addParameter(p, 'targetIdx',[], @(x) isempty(x) || isvector(x));
parse(p, fDnorm, varargin{:});

idx      = p.Results.idx;
pilotIdx = p.Results.pilotIdx;
tgtIdx   = p.Results.targetIdx;

% Формирование векторов строк/столбцов индексов символов.
if isempty(idx) && isempty(pilotIdx) && isempty(tgtIdx)
    error('CHANNEL_COV_TIME: задайте idx или пару pilotIdx/targetIdx.');
elseif ~isempty(idx)
    if ~isempty(pilotIdx) || ~isempty(tgtIdx)
        error('CHANNEL_COV_TIME: задайте либо idx, либо пару pilotIdx/targetIdx.');
    end
    rGrid = idx(:);
    cGrid = idx(:);
else
    if isempty(pilotIdx) || isempty(tgtIdx)
        error('CHANNEL_COV_TIME: задайте пару pilotIdx/targetIdx.');
    end
    rGrid = tgtIdx(:);     % строки (целевые символы)
    cGrid = pilotIdx(:);   % столбцы (пилотные символы)
end

% ---------------------------------------------------------------
% J0-корреляция по разности номеров символов
% ---------------------------------------------------------------
fD = max(fDnorm, 0);
if fD == 0
    % Статичный канал: полная корреляция по времени.
    R = ones(numel(rGrid), numel(cGrid));
    return;
end

mLag = bsxfun(@minus, rGrid, cGrid.');   % Kt x Kp (разности номеров символов)
R    = besselj(0, 2 * pi * fD .* mLag);  % r_t[dm] = J0(2*pi*fDnorm*dm)

end