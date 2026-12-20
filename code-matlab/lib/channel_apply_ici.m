function Y = channel_apply_ici(C, X, N, Ncp, snrLinear)
%CHANNEL_APPLY_ICI  Применение матриц связи ICI к сигналу (К6 ур.(7)).
%
%   Y = channel_apply_ici(C, X, N, Ncp)
%   Y = channel_apply_ici(C, X, N, Ncp, snrLinear)
%
%   Входы:
%     C     - матрицы связи ICI: N x N x nSymbols (см. channel_gen_tv).
%     X     - переданный частотный сигнал, N x nSymbols (пилоты+данные).
%     N     - размер FFT.
%     Ncp   - длина CP (для временной сборки сигнала; используется для
%             передачи в ofdm_modulate/demodulate согласованно с трактом).
%     snrLinear - (необязательно) линейное SNR. Если задано, добавляется
%             белый шум; иначе Y возвращается без шума.
%
%   Выход:
%     Y - принятый сигнал в частотной области, N x nSymbols:
%           Y[m,k] = sum_{k'} C[m,k,k'] X[m,k'] + W[m,k].   (К6 ур.(7)-(8))
%
%   Модель: 
%     Для каждого символа выполняется матричное умножение Y_m = C_m X_m,
%     что эквивалентно модели с полной межподнесущей связью (докоддинг).
%     Сигнал Берётся сразу в частотной области; временной тракт
%     (ofdm_modulate/demodulate) не требуется, т.к. C уже учитывает
%     временную эволюцию канала по (7).
%
%   Соответствие источников:
%     - (7)-(8): Y[k] = sum_{k'} C[k,k'] X[k'] + W[k]           [К6]

Ntot = size(C,1);
if Ntot ~= N, error('CHANNEL_APPLY_ICI: размер C не совпадает с N.'); end
Lsym = size(X,2);

if size(C,3) ~= Lsym
    error('CHANNEL_APPLY_ICI: число символов C не совпадает с X.');
end

Y = zeros(N, Lsym);
for m = 1:Lsym
    Y(:,m) = C(:,:,m) * X(:,m);
end

if nargin >= 5 && ~isempty(snrLinear) && snrLinear > 0
    w = (randn(N, Lsym) + 1j*randn(N, Lsym)) * sqrt(1/(2*snrLinear));
    Y = Y + w;
end

end