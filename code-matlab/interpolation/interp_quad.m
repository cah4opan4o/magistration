function Hfull = interp_quad(Hp, pilotIdx, N, edgeRule)
%INTERP_QUAD  Квадратичная интерполяция LS-оценок канала между пилотами.
%
%   Hfull = interp_quad(Hp, pilotIdx, N, edgeRule)
%
%   Входы:
%     Hp       - LS-оценки на пилотах, размер numPilots x Lsym.
%     pilotIdx - 1-базированный вектор позиций пилотов (numPilots x 1).
%     N        - число поднесущих (размер FFT).
%     edgeRule - обработка краёв: 'hold' (по умолчанию) - за границей
%                держать значение ближайшего пилота; 'linear' - линейная
%                экстраполяция от крайних пилотов (как в interp_linear).
%
%   Выход:
%     Hfull - полный частотный отклик канала, N x Lsym.
%
%   Формула (К9 ур.(35)):
%     Hhat[k] = s(s-1)/2 * H[j-1] + (1 - s^2) * H[j] + s(s+1)/2 * H[j+1],
%     где s = (k - kj) / L,  L - интервал между соседними пилотами,
%     для внутренних пилотов j=2..numPilots-1 (дан ожидаемая сглаженность).
%   Для интервала между пилотом j и j+1 используется тройка (j, j+1, j+2)
%   или (j-1, j, j+1), выбираемая так, чтобы узлы лежали внутри [1,N].
%
%   Источники:
%     - (35): квадратичная интерполяция по трём узлам          [К9, ур.(35)]
%     - выбор тройки и невключение левого пилота - стандартный приём.
%
%   Пример:
%     Hfull = interp_quad(Hp, pilotIdx, cfg.N, 'hold');

if nargin < 4 || isempty(edgeRule), edgeRule = 'hold'; end

[numPilots, Lsym] = size(Hp);
Hfull = zeros(N, Lsym);
kAll  = 1:N;

% Средний шаг пилотов (для нормировки s в ур.(35)).
L = mean(diff(pilotIdx));
if L <= 0
    error('INTERP_QUAD: пилоты должны быть упорядочены по возрастанию.');
end

% Для каждого промежутка между соседними пилотами используем тройку
% (j-1, j, j+1), прижатые к ближайшим пилотам, дающие трёх узловую дугу.
for j = 1:numPilots-1
    k0 = pilotIdx(j);   k1 = pilotIdx(j+1);

    % Выбор тройки: центральный узел j, соседние слева/справа.
    if j == 1
        jc  = 2;        % тройка (1, 2, 3)
    elseif j == numPilots-1
        jc  = numPilots-1;  % тройка (numPilots-2, numPilots-1, numPilots)
    else
        jc  = j;        % тройка (j-1, j, j+1)
    end
    jm1 = max(1, jc-1);
    jp1 = min(numPilots, jc+1);

    Hm = Hp(jm1, :);   Hc = Hp(jc, :);   Hp1 = Hp(jp1, :);
    km = pilotIdx(jm1); kc = pilotIdx(jc); kp1 = pilotIdx(jp1);

    seg = (k0:k1)';          % целевые бины интервала (включая левый пилот)
    s   = (seg - kc) / max(kp1 - km, eps);   % нормированная координата

    % Квадратичная форма (К9 ур.(35)):
    %   s(s-1)/2 * a + (1-s^2) * Hc + s(s+1)/2 * b,
    % где a и b - интерполяционные края тройки.
    alpha = 0.5 * s .* (s - 1);
    beta  = (1 - s.^2);
    gamma = 0.5 * s .* (s + 1);
    Hfull(seg, :) = alpha .* Hm + beta .* Hc + gamma .* Hp1;
end

% Края (вне диапазона покрытия пилотов).
kEnd = pilotIdx(end);
Hfull(kEnd:N, :) = repmat(Hp(end, :), N - kEnd + 1, 1);

switch lower(edgeRule)
    case 'hold'
        Hfull(1:pilotIdx(1), :) = repmat(Hp(1, :), pilotIdx(1), 1);
    case 'linear'
        % Линейная экстраполяция от крайних двух пилотов (левый и правый).
        if numPilots >= 2
            slL  = (Hp(2,:) - Hp(1,:)) / (pilotIdx(2) - pilotIdx(1));
            for k = 1:pilotIdx(1)-1
                Hfull(k,:) = Hp(1,:) + slL * (k - pilotIdx(1));
            end
            slR = (Hp(end,:) - Hp(end-1,:)) / (pilotIdx(end) - pilotIdx(end-1));
            for k = pilotIdx(end)+1:N
                Hfull(k,:) = Hp(end,:) + slR * (k - pilotIdx(end));
            end
        end
    otherwise
        error('INTERP_QUAD: неизвестное правило краёв %s.', edgeRule);
end

end