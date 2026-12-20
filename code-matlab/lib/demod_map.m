function bits = demod_map(syms, M)
%DEMOD_MAP  Жёсткая демодуляция символов в биты (ближайшее созвездие).
%
%   bits = demod_map(syms, M)
%
%   Входы:
%     syms - принятые комплексные символы размером N x L (после эквалайзера).
%     M    - порядок модуляции: 2, 4, 16 (см. mod_map).
%
%   Выход:
%     bits - матрица бит размером (k*N) x L, где k=log2(M), инверсия mod_map.
%            Формат посимвольный (совместим с входом mod_map): для каждого
%            символа первые k бит в колонке задают его биты, т.е. если
%            символ занимает N позиций по колонке, то биты упорядочены
%            как [b0_с1; b1_с1; b0_с2; b1_с2; ...].
%
%   Для каждой точки выбирается символ созвездия с наименьшим евклидовым
%   расстоянием и выдаются его биты (жёсткое решение). Реализация
%   векторизована.
%
%   Пример:
%     b  = demod_map(syms_est, 16);

k  = log2(M);
[N, L] = size(syms);

switch M
    case 2
        bits = double(real(syms) >= 0);

    case 4
        b0 = real(syms) >= 0;   % N x L (бит0 = знак Re)
        b1 = imag(syms) >= 0;   % N x L (бит1 = знак Im)
        % Интерливинг: [b0_с1; b1_с1; b0_с2; b1_с2; ...]
        T = cat(3, b0, b1);     % N x L x 2
        bits = reshape(permute(T, [3 1 2]), 2*N, L);

    case 16
        a = [-3 -1 1 3] / sqrt(10);          % 1 x 4 уровни
        sv = syms(:);                        % (N*L) x 1
        [~, indR] = min(abs(real(sv) - a), [], 2);   % (N*L) x 1
        [~, indI] = min(abs(imag(sv) - a), [], 2);
        invmap = [0 1 3 2];
        binR = invmap(indR);                 % индекс амплитуды -> битовый индекс
        binI = invmap(indI);
        b0R = bitget(binR, 2);               % старший бит
        b1R = bitget(binR, 1);               % младший бит
        b0I = bitget(binI, 2);
        b1I = bitget(binI, 1);
        % Интерливинг посимвольно: [b0R;b1R;b0I;b1I] на символ.
        T = cat(3, reshape(b0R,N,L), reshape(b1R,N,L), ...
                   reshape(b0I,N,L), reshape(b1I,N,L));   % N x L x 4
        bits = reshape(permute(T, [3 1 2]), 4*N, L);

    otherwise
        error('DEMOD_MAP: неподдерживаемый M=%d.', M);
end

end