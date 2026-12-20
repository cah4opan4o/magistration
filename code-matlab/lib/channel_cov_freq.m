function R = channel_cov_freq(N, tauRmsNorm, varargin)
%CHANNEL_COV_FREQ  Частотная ковариация канала для экспоненциального PDP.
%
%   R = channel_cov_freq(N, tauRmsNorm)
%   R = channel_cov_freq(N, tauRmsNorm, 'idx', idx)   (подмножество бинов)
%   R = channel_cov_freq(..., 'pilotIdx', pIdx, 'targetIdx', aIdx)  (Rap)
%
%   Входы:
%     N          - размер FFT (число поднесущих).
%     tauRmsNorm - нормированная RMS задержка: tauRmsNorm = tauRms_отсч/N
%                  (или tauRms_сек * Delta_f). Для согласования с
%                  channel_gen_fading в режиме continuousDelay берётся
%                  tauRms_отсч/N.
%   Опционально:
%     'idx'      - вектор индексов (1..N), для которых строится квадратная
%                  подковариация (например, пилотные бины -> Rpp).
%     'pilotIdx' - индексы пилотных бинов (столбцы Rap).
%     'targetIdx'- индексы целевых (оцениваемых) бинов (строки Rap).
%     (одновременно задаются только либо 'idx', либо пара pilot/target).
%
%   Выход:
%     R - матрица корреляции размера K x K (при 'idx') либо
%         numel(targetIdx) x numel(pilotIdx) (при pilot/target парах).
%
%   Модель частотной корреляции (К7 ур.(18), К2 ур.(5)):
%         r_f[d] = 1 / (1 + j*2*pi*tauRmsNorm*d),
%   где d - разность FFT-бинов (частотный лаг в единицах Delta_f), а
%   tauRmsNorm = tauRms*Delta_f. Матрица R строится по элементам
%         R[i,j] = r_f[ idx_i - idx_j ]  (или a_i - p_j).
%
%   Соответствие источников:
%     - (18): r_f[d] = (1+j*2*pi*tau_rms*d*Delta_f)^{-1}        [К7]
%     - (22): Rpp[i,j]=r_f[p_i-p_j], Rap[i,j]=r_f[a_i-p_j]       [К2]
%
%   Замечание о согласованности:
%     Для индексов p_i, p_j, фактически занятых под пилоты, разность бинов
%     (p_i-p_j) должна использоваться как есть (не кратная шагу пилотов) -
%     см. источник (22): "Use the actual-bincovariance". См. Source Checks
%     в дайджесте.
%
%   Пример:
%     Rpp = channel_cov_freq(N, tauRms/N, 'idx', pilotIdx);
%     Rap = channel_cov_freq(N, tauRms/N, 'targetIdx', dataIdx, 'pilotIdx', pilotIdx);

% ---------------------------------------------------------------
% Разбор аргументов
% ---------------------------------------------------------------
p = inputParser;
addRequired(p, 'N',        @(x) isscalar(x) && x > 0);
addRequired(p, 'tauRmsNorm', @(x) isscalar(x) && x >= 0);
addParameter(p, 'idx',      [], @(x) isempty(x) || isvector(x));
addParameter(p, 'pilotIdx', [], @(x) isempty(x) || isvector(x));
addParameter(p, 'targetIdx',[], @(x) isempty(x) || isvector(x));
parse(p, N, tauRmsNorm, varargin{:});

idx      = p.Results.idx;
pilotIdx = p.Results.pilotIdx;
tgtIdx   = p.Results.targetIdx;

% Формирование векторов строк/столбцов индексов (1-базированных).
if isempty(idx) && isempty(pilotIdx) && isempty(tgtIdx)
    % Полная ковариация по всем поднесущим: R_HH размером N x N.
    idx = (1:N).';
    rGrid = idx;
    cGrid = idx;
elseif ~isempty(idx)
    if ~isempty(pilotIdx) || ~isempty(tgtIdx)
        error('CHANNEL_COV_FREQ: задайте либо idx, либо пару pilotIdx/targetIdx.');
    end
    rGrid = idx(:);
    cGrid = idx(:);
else
    if isempty(pilotIdx) || isempty(tgtIdx)
        error('CHANNEL_COV_FREQ: задайте пару pilotIdx/targetIdx.');
    end
    rGrid = tgtIdx(:);   % строки (целевые бины)
    cGrid = pilotIdx(:); % столбцы (пилотные бины)
end

% ---------------------------------------------------------------
% Построение корреляции по разности бинов
% ---------------------------------------------------------------
tau = max(tauRmsNorm, 0);
if tau == 0
    % Плоский канал: полная корреляция.
    R = ones(numel(rGrid), numel(cGrid));
    return;
end

% Разность FFT-бинов (лаг в единицах Delta_f).
dLag = bsxfun(@minus, rGrid, cGrid.');   % Kt x Kp (или K x K)

% r_f[d] = 1/(1 + j*2*pi*tauRmsNorm*d)   (К7 ур.(18)).
R = 1 ./ (1 + 1j * 2 * pi * tau .* dLag);

end