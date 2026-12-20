function [SIR, Pici, Psig] = calc_ici_sir(C)
%CALC_ICI_SIR  Отношение сигнал/интерференция (SIR) из-за ICI (К6).
%
%   [SIR, Pici, Psig] = calc_ici_sir(C)
%
%   Вход:
%     C - матрицы связи ICI: N x N x nSymbols (см. channel_gen_tv).
%
%   Выходы:
%     SIR  - отношение сигнал/интерференция по ICI, это среднее по символам
%            и поднесущим (линейное). SIR = Psig / Pici.
%     Pici - полная мощность межподнесущей утечки: sum_k sum_{k'~=k}|C[k,k']|^2
%            (среднее по символам).
%     Psig - полная мощность диагонального отклика: sum_k |C[k,k]|^2
%            (среднее по символам).
%
%   Модель (К6 ур.(7)-(8)): при единичных iid X[m,k] (E|X|^2=1) мощность
%   ICI на тоне k равна sum_{k'~=k}|C[k,k']|^2, а полезная - |C[k,k]|^2.
%   SIR = (sum_k|C[k,k]|^2) / (sum_k sum_{k'~=k}|C[k,k']|^2).
%
%   Интерпретация для быстрых каналов: с ростом fDnorm SIR падает — ICI
%   становится доминирующим источником ошибки, не устранимым усреднением
%   шума (ошибка-пол оценщиков и BER-пол). SIR даёт верхний предел
%   достижимого SNR на оценку диагонального канала.
%
%   Соответствие источников:
%     - (7)-(8): полная модель Y=СX+W, ICI = sum_{k'~=k} C[k,k']X[k'] [К6]

N    = size(C,1);
nSym = size(C,3);

Psig = 0; Pici = 0;
for m = 1:nSym
    Cm = C(:,:,m);
    d  = diag(Cm);
    Psig = Psig + sum(abs(d).^2);
    Pici = Pici + sum(abs(Cm).^2,'all') - sum(abs(d).^2);
end
Psig = Psig / nSym;
Pici = Pici / nSym;

if Pici > 0
    SIR = Psig / Pici;
else
    SIR = Inf;          % статичный канал: ICI отсутствует
end

end