function plot_constellation(syms, M, figName)
%PLOT_CONSTELLATION  Построение созвездия (диаграммы рассеяния).
%
%   plot_constellation(syms, M, figName)
%
%   Входы:
%     syms   - скомплексованные принятые/эквалайзированные символы.
%     M      - порядок модуляции (2, 4, 16) для отметки точек созвездия.
%     figName- (необ.) заголовок фигуры.
%
%   Построение:
%     Точки syms на комплексной плоскости + эталонные точки созвездия
%     единичной мощности (красные кресты). Используется после эквалайзера
%     для визуальной проверки качества демодуляции.
%
%   Пример:
%     plot_constellation(Xhat(:), cfg.M, 'QPSK после ZF');

figure;
plot(real(syms(:)), imag(syms(:)), 'b.', 'MarkerSize', 4); hold on;

% Эталонные точки созвездия.
k  = log2(M);
% Простейший способ: сгенерировать все комбинации бит и отобразить.
idx = 0:M-1;
switch M
    case 2
        ref = [-1 1];
    case 4
        ref = ( [-1 1 -1 1] + 1j*[-1 -1 1 1] )/sqrt(2);
    case 16
        a = [-3 -1 1 3]/sqrt(10);
        [I, Q] = meshgrid(a, a);
        ref = I(:) + 1j*Q(:);
    otherwise
        ref = [];
end

if ~isempty(ref)
    plot(real(ref), imag(ref), 'rx', 'MarkerSize', 10, 'LineWidth', 1.5);
end

grid on; axis equal;
xlabel('Re'); ylabel('Im');
if nargin >= 3 && ~isempty(figName)
    title(figName);
else
    title(sprintf('Созвездие (M=%d)', M));
end

end