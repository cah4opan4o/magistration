function Hfull = interp_spline(Hp, pilotIdx, N, edgeRule)
%INTERP_SPLINE  Кубическая сплайн-интерполяция LS-оценок канала на пилотах.
%
%   Hfull = interp_spline(Hp, pilotIdx, N, edgeRule)
%
%   Входы:
%     Hp       - LS-оценки на пилотах, размер numPilots x Lsym.
%     pilotIdx - 1-базированный вектор позиций пилотов (numPilots x 1).
%     N        - число поднесущих (размер FFT).
%     edgeRule - обработка краёв: 'hold' (по умолчанию) - за границей
%                крайнего пилота держать его значение; 'linear' - линейная
%                экстраполяция от крайних пилотов.
%
%   Выход:
%     Hfull - полный частотный отклик канала, N x Lsym.
%
%   Метод: кубический сплайн проходит через все пилотные узлы и интерполирует
%   в каждом промежутке (К7 Program 6.3, дайджест (37), К7, программа 6.3). Используется стандартная
%   сплайн-интерполяция MATLAB (interp1, 'spline') вдоль частотных индексов.
%   Для узлов задаётся невнеузловая условия производных.
%
%   Источники:
%     - кубический сплайн через пилотные узлы: [К7, P6.3], [К9, ур.(38)].
%
%   Пример:
%     Hfull = interp_spline(Hp, pilotIdx, cfg.N, 'hold');

if nargin < 4 || isempty(edgeRule), edgeRule = 'hold'; end

[numPilots, Lsym] = size(Hp);

% Подготовка узлов (каждая колонка символа - отдельная сплайн-кривая).
x  = pilotIdx(:).';              % 1 x numPilots
xq = (1:N).';                    % N x 1
Hfull = zeros(N, Lsym);
for l = 1:Lsym
    Hfull(:, l) = interp1(x, Hp(:, l).', xq, 'spline');
end

% Обработка краёв: interp1('spline') экстраполирует полиномом за крайние
% узлы, что нежелательно для шумных оценок. Переопределяем края явно.
kEnd = pilotIdx(end);
switch lower(edgeRule)
    case 'hold'
        Hfull(1:pilotIdx(1), :)   = repmat(Hp(1, :),    pilotIdx(1),        1);
        Hfull(kEnd:N, :)          = repmat(Hp(end, :),  N - kEnd + 1,       1);
    case 'linear'
        if numPilots >= 2
            slL = (Hp(2,:) - Hp(1,:)) / (pilotIdx(2) - pilotIdx(1));
            for k = 1:pilotIdx(1)-1,  Hfull(k,:) = Hp(1,:) + slL*(k - pilotIdx(1)); end
            slR = (Hp(end,:) - Hp(end-1,:)) / (pilotIdx(end) - pilotIdx(end-1));
            for k = kEnd+1:N,         Hfull(k,:) = Hp(end,:) + slR*(k - pilotIdx(end)); end
        end
    otherwise
        error('INTERP_SPLINE: неизвестное правило краёв %s.', edgeRule);
end

end