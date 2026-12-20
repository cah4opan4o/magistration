function Hfull = interp_linear(Hp, pilotIdx, N, edgeRule)
%INTERP_LINEAR  Линейная интерполяция LS-оценок канала на пилотах.
%
%   Hfull = interp_linear(Hp, pilotIdx, N, edgeRule)
%
%   Входы:
%     Hp       - LS-оценки на пилотах, размер numPilots x Lsym.
%     pilotIdx - 1-базированный вектор позиций пилотов (numPilots x 1).
%     N        - число поднесущих (размер FFT).
%     edgeRule - обработка краёв: 'hold' (по умолчанию) - за границей крайнего
%                пилота держим его значение; 'extend' - линейная
%                экстраполяция от двух крайних пилотов.
%
%   Выход:
%     Hfull - полный частотный отклик канала, N x Lsym.
%
%   Формула (дайджест (17), К9 (18)):
%     Hhat[k] = Hhat_LS[kj] + (k-kj)/(k_{j+1}-kj) * (Hhat_LS[k_{j+1}] - Hhat_LS[kj]),
%     kj <= k <= k_{j+1}.
%
%   Соответствие формул из OFDM_Channel_Estimation_Digest_EN.txt:
%     - (17): линейная интерполяция по фактическим FFT-бинам        [К9].
%
%   Замечания:
%     - Края: по плану (Сводка, §4.2) правило фиксируется заранее. Здесь
%       'hold' - простейший вариант, устойчивый к выбросам.
%     - При numPilots = N функция возвращает исходные оценки (нет интерполяции).
%
%   Пример:
%     Hfull = interp_linear(Hp, pilotIdx, cfg.N, 'hold');

if nargin < 4 || isempty(edgeRule), edgeRule = 'hold'; end

[numPilots, Lsym] = size(Hp);
Hfull = zeros(N, Lsym);

% Полные частотные индексы (1-базированные).
kAll = 1:N;
numJ = numPilots;

for j = 1:numJ-1
    k0 = pilotIdx(j);     k1 = pilotIdx(j+1);
    H0 = Hp(j, :);        H1 = Hp(j+1, :);
    % Индексы внутри интервала (включая левый пилот, правый - в след. итер).
    seg = (k0:k1)';
    t   = ( (seg - k0) / (k1 - k0) );          % нормировка 0..1
    Hfull(seg, :) = (1 - t) .* H0 + t .* H1;
end

% Правый крайний пилот (интервал от последнего пилота до N).
kEnd = pilotIdx(end);
Hfull(kEnd:N, :) = repmat(Hp(end, :), N - kEnd + 1, 1);

switch lower(edgeRule)
    case 'hold'
        % Левый край: от 1 до первого пилота держим значение первого пилота.
        Hfull(1:pilotIdx(1), :) = repmat(Hp(1, :), pilotIdx(1), 1);
    case 'extend'
        % Линейная экстраполяция от двух первых/последних пилотов.
        % Левый край:
        if numPilots >= 2
            kA = pilotIdx(1); kd = pilotIdx(2) - pilotIdx(1);
            HA = Hp(1, :);     HB = Hp(2, :);
            slope = (HB - HA) / (pilotIdx(2) - pilotIdx(1));
            for k = 1:kA-1
                Hfull(k, :) = HA + slope * (k - kA);
            end
        else
            Hfull(1:pilotIdx(1), :) = repmat(Hp(1, :), pilotIdx(1), 1);
        end
        % Правый край:
        if numPilots >= 2
            kA = pilotIdx(end-1); HB = Hp(end-1, :); kB = pilotIdx(end); HC = Hp(end, :);
            slope = (HC - HB) / (kB - kA);
            for k = kB+1:N
                Hfull(k, :) = HC + slope * (k - kB);
            end
        end
    otherwise
        error('INTERP_LINEAR: неизвестное правило краёв %s.', edgeRule);
end

end