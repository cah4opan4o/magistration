function [X, pilotIdx, Xp] = pilot_insert(Xdata, numPilots, M, pilotIdxIn)
%PILOT_INSERT  Вставка comb-пилотов в массив данных OFDM-символов.
%
%   [X, pilotIdx, Xp] = pilot_insert(Xdata, numPilots, M)
%   [X, pilotIdx, Xp] = pilot_insert(Xdata, numPilots, M, pilotIdx)
%
%   Входы:
%     Xdata     - матрица данных-символов размером N x Lsym (единичная
%                 средняя мощность |X|^2 = 1), поднесущие по строкам.
%     numPilots - число пилотов на символ (comb-распределение). Должно
%                 делиться способом, чтобы пилоты покрывали N позиций.
%     M         - порядок модуляции (для единичной нормировки пилотов).
%     pilotIdxIn - (опционально) 1-базированный вектор явных позиций
%                 пилотов (numPilots x 1). Если задан, используется он
%                 вместо автоматического round-расчёта. Позволяет
%                 согласовать вставку пилотов с внешними индексами
%                 (например, равномерными 1:L:N для DFT/FIR интерполяции).
%
%   Выходы:
%     X        - матрица с вставленными пилотами, размер N x Lsym.
%     pilotIdx - фактически использованный 1-базированный вектор позиций
%                пилотов в каждом символе (1 x numPilots).
%     Xp       - пилотные значения на позициях (numPilots x 1), единичного модуля.
%
%   Comb-распределение (К9 ур.(16), Hsieh & Wei К4 ур.(8)):
%     По умолчанию пилоты равномерно размещены:
%        pilotIdx = 1 + round(0:N-1/(numPilots-1):N-1).
%     Если задан pilotIdxIn, используются именно эти позиции.
%     Остальные позиции занимают данные. Пилотные значения - единичного
%     модуля (например, +1/sqrt(2)*(1+1j) для QPSK-семейства).
%
%   Соответствие источников:
%     - (16): X(k) = x_p(m) на пилотах, inf.data иначе          [К9].
%     - пилоты единичной мощности |Xp|^2 = 1                     [К7/К4].
%
%   Пример:
%     [X, pIdx, Xp] = pilot_insert(Xdata, 8, 4);
%     L = N/numPilots;
%     [X, pIdx, Xp] = pilot_insert(Xdata, numPilots, M, 1:L:N);

N    = size(Xdata, 1);
Lsym = size(Xdata, 2);

% Явные пилотные позиции, если заданы; иначе round-расчёт по умолчанию.
if nargin >= 4 && ~isempty(pilotIdxIn)
    pilotIdx = pilotIdxIn(:).';
    if numel(pilotIdx) ~= numPilots
        error('PILOT_INSERT: длина pilotIdxIn (%d) != numPilots (%d).', numel(pilotIdx), numPilots);
    end
    if any(pilotIdx < 1) || any(pilotIdx > N)
        error('PILOT_INSERT: позиции пилотов вне диапазона 1..N.');
    end
else
    if numPilots == 1
        pilotIdx = 1;
    else
        pilotIdx = round(1 + (0:numPilots-1) * (N-1) / (numPilots-1));
    end
end

% Пилотные значения единичного модуля (реально-положительные пилоты, 1),
% единичной мощности. Для N общих тонов и numPilots пилотов их мощность не
% должна искажать Es; используем |Xp|=1.
assert(numPilots>=1 && all(pilotIdx==fix(pilotIdx)) && numel(unique(pilotIdx))==numPilots, ...
    'Позиции пилотов должны быть уникальными целыми числами.');
Xp = ones(numPilots, 1);

% Копия данных и подстановка пилотов (позиции одинаковы во всех символах).
X = Xdata;
X(pilotIdx, :) = Xp * ones(1, Lsym);   % повтор пилотов на каждый символ

end