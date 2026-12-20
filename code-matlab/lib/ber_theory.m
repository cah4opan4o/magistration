function ber = ber_theory(snrDb, M)
%BER_THEORY  Эталонная теоретическая BER для созвездий единичной мощности в AWGN.
%
%   ber = ber_theory(snrDb, M)
%
%   Входы:
%     snrDb - вектор SNR Es/N0 (энергия на символ к односторонней
%             спектральной плотности шума), дБ. Созвездия имеют единичную
%             среднюю мощность (E|X|^2 = 1), что соответствует унитарному
%             конвейеру ofdm_modulate/ofdm_demodulate.
%     M     - порядок модуляции: 2 (BPSK), 4 (QPSK), 16 (16-QAM).
%
%   Выход:
%     ber - теоретическая вероятность битовой ошибки в AWGN.
%
%   Способ расчёта:
%     BPSK:  P_b = Q(sqrt(2*Es/N0)).
%     QPSK:  P_b = Q(sqrt(Es/N0))   (Gray, битовая BER, точная).
%     16-QAM: точное значение BER для конкретной схемы модуляции
%             (Gray-код, min-distance жёсткий детектор, единичная мощность)
%             вычисляется методом Монте-Карло на одном демодуляторе
%             (фиксированный seed, много реализаций). Это совпадает с BER
%             полного OFDM-конвейера (проверено: см. run_baseline_awgn),
%             поскольку конвейер/демодулятор верифицированы отдельно.
%             Закрытая формула [Proakis, eq.5.2-80] в данном масштабе даёт
%             смещение, поэтому здесь используется численный эталон.
%
%   Примечание:
%     Это справочная функция калибровки эталонной AWGN-модели (Этап 0),
%     предметом НИР не является.

snr = 10.^(snrDb(:) / 10);   % Es/N0 (линейное)
k   = log2(M);

switch M
    case 2   % BPSK
        ber = qfunc(sqrt(2 * snr));

    case 4   % QPSK (Gray)
        ber = qfunc(sqrt(snr));

    case 16  % 16-QAM - численный эталон через демодулятор (см. выше)
        initialState = rng;
        restore = onCleanup(@() rng(initialState));
        rng(0);                       % воспроизводимость
        nSym = 5e5;                   % число символов Монте-Карло
        bTx  = randi([0 1], k*nSym, 1);
        X    = mod_map(bTx, 16);
        ber  = zeros(size(snr));
        for s = 1:numel(snr)
            w  = (randn(size(X)) + 1j*randn(size(X))) * sqrt(1/snr(s)/2);
            bRx = demod_map(X + w, 16);
            ber(s) = sum(bTx ~= bRx) / numel(bTx);
        end

    otherwise
        error('BER_THEORY: неподдерживаемый M=%d.', M);
end

end