function Hfull = interp_dft(Hp, pilotIdx, N, edgeRule)
%INTERP_DFT  DFT (sinc) интерполяция LS-оценок канала на равномерных пилотах.
%
%   Hfull = interp_dft(Hp, pilotIdx, N, edgeRule)
%
%   Входы:
%     Hp       - LS-оценки на пилотах, размер numPilots x Lsym.
%     pilotIdx - 1-базированный вектор позиций пилотов, РАВНОМЕРНЫЙ с шагом
%                L = N/numPilots, первый пилот в позиции 1:
%                pilotIdx = 1 : L : N.
%     N        - число поднесущих (размер FFT).
%     edgeRule - 'hold' (по умолчанию): за границей покрытия пилотов держать
%                значение ближайшего пилота.
%
%   Выход:
%     Hfull - полный частотный отклик канала, N x Lsym.
%
%   Метод (кусками из диджеста ур.(38), К9 ур.(20)-(22)):
%     Идеальная sinc-интерполяция равноотстоящей выборки канала с шагом L
%     на периоде N:
%         Hfull[k] = sum_j Hp[j] * sinc( (k - k_j) / L ),
%     где k_j = pilotIdx(j). Это эквивалент последовательности
%         G = DFT_{Np}(Ĥ_pilot),  zero-pad до длины N,  IDFT_N,
%     но в прямом виде численно устойчивее (без краевых артефактов
%     симметричного размещения спектра). Коэффициенты нормируются по каждой
%     строке, чтобы постоянная оценка передавалась без искажений.
%
%   Замечание (Source Checks к ур.(38)): метод предполагает равномерно
%   распределённые пилоты с шагом L и выравнивание по FFT-бинам.
%
%   Источники:
%     - (38): неприрывная sinc-интерполяция (IDFT-DFT)   [К9, ур.(20)-(22)].
%
%   Пример:
%     pIdx = 1 : N/numPilots : N;
%     Hfull = interp_dft(Hp, pIdx, cfg.N, 'hold');

if nargin < 4 || isempty(edgeRule), edgeRule = 'hold'; end

[numPilots, Lsym] = size(Hp);

% Проверка равномерности и выравнивания (первый пилот в 1, шаг L).
L = N / numPilots;
goal = 1 + (0:numPilots-1)*L;
if numel(pilotIdx) ~= numPilots || max(abs(pilotIdx(:) - goal(:))) > 1e-9
    error('INTERP_DFT: ожидаются равномерные пилоты pilotIdx=1:L:N, L=N/numPilots.');
end

% --- Идеальная sinc-интерполяция --------------------------------------
kTarget = (1:N).';                    % N x 1
rel = bsxfun(@minus, kTarget, pilotIdx(:).');   % N x numPilots
v   = rel / L;
sincV = ones(size(rel));
nz = abs(v) > 1e-12;
sincV(nz) = sin(pi*v(nz)) ./ (pi*v(nz));

% Нормировка строк (сохранение постоянной составляющей).
rowSum = sum(sincV, 2);
rowSum(~(rowSum>0)) = 1;
B = bsxfun(@rdivide, sincV, rowSum);

Hfull = B * Hp;                       % N x Lsym

% --- Края (вне покрытия пилотов) ---------------------------------------
% Матрица B уже даёт полную интерполяцию; переопределяем края явно для
% устойчивости (за пределами крайних пилотов - реконструкция всё же значима,
% поэтому правило 'hold' лишь удерживает значение на самых границах).
kEnd = pilotIdx(end);
switch lower(edgeRule)
    case 'hold'
        Hfull(1:pilotIdx(1), :) = repmat(Hp(1, :),   pilotIdx(1),   1);
        Hfull(kEnd+1:N, :)      = repmat(Hp(end, :), N - kEnd,      1);
    otherwise
        error('INTERP_DFT: неизвестное правило краёв %s.', edgeRule);
end

end