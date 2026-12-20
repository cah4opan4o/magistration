function [ber, nBitErr, nBit] = calc_ber(bTx, bRx)
%CALC_BER  Расчёт вероятности битовой ошибки (метрика BER).
%
%   [ber, nBitErr, nBit] = calc_ber(bTx, bRx)
%
%   Входы:
%     bTx  - переданная битовая последовательность (0/1), вектор или матрица.
%     bRx  - принятая битовая последовательность той же размерности.
%
%   Выходы:
%     ber     - BER = число ошибочных бит / всего бит.
%     nBitErr - число ошибочных бит.
%     nBit    - общее число бит.
%
%   Метрика из плана сравнения (OFDM_Channel_Estimation_Digest_EN, ур.(55)):
%     BER = N_bit,err / N_bit.
%
%   Соответствие формул из методического документа:
%     - BER, BLER (55): BER = N_bit,err / N_bit, BLER = N_block,err / N_block.
%
%   Пример:
%     [ber, ne, nb] = calc_ber(bTx, bRx);

% Приведение к векторам-столбцам и контроль размеров.
bTx = bTx(:);
bRx = bRx(:);
assert(numel(bTx)==numel(bRx),'Длины битовых последовательностей различаются.');
nBit = numel(bTx);

if nBit == 0
    ber  = NaN;
    nBitErr = 0;
    return;
end

nBitErr = sum(bTx ~= bRx);
ber     = nBitErr / nBit;

end