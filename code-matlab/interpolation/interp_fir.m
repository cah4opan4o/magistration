function Hfull = interp_fir(Hp, pilotIdx, N, Lfir, shape)
%INTERP_FIR  Низкочастотная FIR-интерполяция LS-оценок канала между пилотами.
%
%   Hfull = interp_fir(Hp, pilotIdx, N, Lfir, shape)
%
%   Входы:
%     Hp       - LS-оценки на пилотах, размер numPilots x Lsym.
%     pilotIdx - 1-базированный вектор позиций пилотов (равномерный, шаг L).
%     N        - число поднесущих (размер FFT).
%     Lfir     - длина FIR в отводах (по умолчанию ~2*L, L=шаг пилотов).
%     shape    - окно: 'hann' (по умолч.) или 'rect'.
%
%   Выход:
%     Hfull - полный частотный отклик канала, N x Lsym.
%
%   Метод (дайджест (36), К9 §V, из диджеста):
%     v_m[jL] = Ĥ_m[j] на пилотных позициях,  0 между,
%     Ĥ_m[k0+κ] = sum_{r=0}^{Lfir-1} b[r] v_m[κ-r],
%   что эквивалентно интерполяции низкочастотным FIR-импульсом
%     Hfull[k] = sum_j Hp[j] * b(k - k_j),   k_j = pilotIdx(j),
%   где b(v) = sinc(v/L) * win(v) - оконный sinc-интерполятор длительности L
%   и длины окна Lfir. Веса нормируются по каждой целевой точке (сумма = 1),
%   поэтому постоянная оценка Hp=const передаётся без искажений.
%
%   Источники:
%     - (36): zero-вставка и FIR-фильтрация                  [К9, §V, ур.(36)].
%
%   Пример:
%     Hfull = interp_fir(Hp, pilotIdx, cfg.N, 17, 'hann');

if nargin < 4 || isempty(Lfir),  Lfir  = []; end
if nargin < 5 || isempty(shape), shape = 'hann'; end

[numPilots, Lsym] = size(Hp);

% Шаг пилотов (равномерные пилоты).
d = diff(pilotIdx);
if numPilots > 1 && max(abs(d - d(1))) > 1e-9
    error('INTERP_FIR: пилоты должны быть равномерно распределены.');
end
L = max(1, round(mean(d)));

if isempty(Lfir), Lfir = 2*L; end
Lfir = max(1, min(round(Lfir), N));
if mod(Lfir,2) == 0, Lfir = Lfir + 1; end   % нечётная, симметричная

% --- Синтез интерполирующего low-pass (оконный sinc) --------------------
assert(Lfir>=3,'Минимальная нечётная длина оконного FIR равна 3.');
half = (Lfir - 1) / 2;

% Относительные сдвиги целевых бинов относительно пилотов: N x numPilots.
rel = bsxfun(@minus, (1:N).', pilotIdx(:).');        % N x numPilots

% Усечённый идеальный интерполирующий импульс.
v = rel / L;                                        % нормированный сдвиг
sincV = ones(size(v));
nz = abs(v) > 1e-12;
sincV(nz) = sin(pi*v(nz)) ./ (pi*v(nz));

switch lower(shape)
    case 'hann'
        winV = 0.5 * (1 + cos(2*pi*rel / (Lfir-1)));
    otherwise
        winV = ones(size(v));
end
winV(abs(rel) > half) = 0;                          % обрезка окна

B = sincV .* winV;                                  % N x numPilots

% Нормировка строк (сохранение постоянной составляющей).
rowSum = sum(B, 2);
rowSum(~(rowSum>0)) = 1;
B = bsxfun(@rdivide, B, rowSum);

% --- Применение весов ---------------------------------------------------
Hfull = B * Hp;                                     % N x Lsym

end