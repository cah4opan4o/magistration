function H = channel_gen_fading(cfg)
%CHANNEL_GEN_FADING  Генерация многолучевого замирающего канала (частотный отклик).
%
%   H = channel_gen_fading(cfg)
%
%   Вход:
%     cfg - struct параметров (см. cfg_default). Используемые поля:
%           N        - размер FFT (число поднесущих).
%           nSymbols - число OFDM-символов.
%           Ncp      - длина CP (максимально достижимые задержки <= Ncp).
%           numPaths - число лучей (по умолчанию 4).
%           pdpType  - 'exp' (экспоненциальный PDP) или 'uni' (равномерный).
%           tauRms   - RMS разброс задержек (для 'exp'), в отсчётах.
%           fDnorm   - нормированный допплер f_Dmax*T_sym* (по умолч. 1e-3).
%           continuousDelay - false (по умолч.): задержки дискретные
%                      (0..Ncp-1), как на Этапе 1; true: задержки
%                      непрерывные (экспоненциальные со средн. tauRms,
%                      или равномерные в [0, Ncp)) - согласованно с
%                      ковариационной моделью LMMSE (К7 ур.(18)).
%           nOsc     - число осцилляторов метода Jakes (по умолч. 24).
%
%   Выход:
%     H - матрица частотного отклика размером N x nSymbols:
%         H[m,k] - отклик на символ m, поднесущую k.
%
%   Модель канала:
%     Импульсный отклик (К3 ур.(3), К9 ур.(4)):
%         h(t,tau) = sum_i gamma_i(t) delta(tau-tau_i),
%     где gamma_i(t) - независимые комплексные гауссовские (Rayleigh)
%     процессы с мощностями sigma_i^2 (PDP), нормированными на 1.
%
%     Временная корреляция луча - Jakes (К3 ур.(47), К7 ур.(18)):
%         r_t[dm] = J0(2*pi*fDnorm*dm),  fDnorm = f_Dmax*T_sym.
%     Для эффективной генерации используется классический метод суммы
%     синусоид (sum-of-sinusoids), аппроксимирующий J0-корреляцию за O(N*Nosc):
%         z[m] = (1/sqrt(Nosc)) sum_{n} exp( j(2*pi*fDnorm*cos(2*pi*n/Nosc)*m + phi_n) ).
%
%     Частотный отклик (К9; К7 гл.6): H[k] = sum_l h[l] exp(-j*2*pi*k*l/N),
%     нормирован так, что E|H[k]|^2 = 1 (до Parseval при нормировке лучей к 1
%     по мощности; см. Примечание ниже).
%
%   Формулы источников:
%     - модель (3), временная корреляция (47), нормировка мощности [К3/К2].
%     - метод суммы синусоид для J0-корреляции - стандартный приём
%       моделирования канала (Jakes 1974; классические реализации в [К7/К9]).
%
%   Примечание о нормировке:
%     Используется неунитарный DFT H = fft(h). При сумме мощностей лучей = 1
%     средняя мощность отклика на поднесущую |H[k]|^2 ~ 1 (Parseval), что
%     согласовано с ковариационными моделями (К2 ур.(21)).
%
%   Пример:
%     H = channel_gen_fading(cfg_default());

% --- Параметры по умолчанию ------------------------------------------
N        = cfg.N;
nSym     = cfg.nSymbols;
Ncp      = cfg.Ncp;

numPaths = 4;
if isfield(cfg, 'numPaths'), numPaths = cfg.numPaths; end

pdpType  = 'exp';
if isfield(cfg, 'pdpType'), pdpType = cfg.pdpType; end

fDnorm   = 1e-3;
if isfield(cfg, 'fDnorm'), fDnorm = cfg.fDnorm; end

nOsc     = 24;
if isfield(cfg, 'nOsc'), nOsc = cfg.nOsc; end

contDelay = false;
if isfield(cfg, 'continuousDelay'), contDelay = cfg.continuousDelay; end

% --- Задержки лучей и мощности (PDP) ----------------------------------
if numPaths > Ncp + 1
    error('CHANNEL_GEN_FADING: число лучей %d превышает CP %d.', numPaths, Ncp+1);
end

if strcmpi(pdpType, 'exp')
    tauRms = 1;
    if isfield(cfg, 'tauRms'), tauRms = cfg.tauRms; end
    if contDelay
        % Непрерывные экспоненциальные задержки со средним tauRms
        % (в отсчётах). Эмпирическая частотная корреляция тогда согласована
        % с моделью LMMSE r_f[d]=(1+j*2*pi*tauRms*d*Delta_f)^{-1} (К7 ур.(18)),
        % поскольку корреляция частотного отклика есть преобразование Фурье
        % непрерывного экспоненциального PDP p(tau)~exp(-tau/tauRms).
        delayS  = -tauRms * log(rand(numPaths, 1));
        delayS  = mod(delayS, Ncp);          % ограничение CP
        p       = ones(1, numPaths);         % мощности уже в эксп. распределении
    else
        delayS = 0:numPaths-1;
        p      = exp(-delayS / max(tauRms, 1e-6));
    end
else
    if contDelay
        delayS = Ncp * rand(numPaths, 1);    % равномерно в [0, Ncp)
        p      = ones(1, numPaths);
    else
        delayS = round(linspace(0, Ncp-1, numPaths));   % задержка <= Ncp-1
        p      = ones(1, numPaths);
    end
end
p = p / sum(p);

% --- Генерация Jakes-коррелированных коэффициентов лучей -------------
% Для каждого луча генерируется независимый процесс с точной J0-корреляцией
% спектральным методом (см. gen_jakes_process): z_i[m] ~ CN(0,1),
%   r[d] = J0(2*pi*fDnorm*d)  (К3 ур.(47), К7 ур.(18)).

if contDelay
    % Непрерывные задержки: частотный отклик строится напрямую как
    %   H[k] = sum_i sqrt(p_i) * gamma_i[m] * exp(-j*2*pi*k*tau_i/N).
    % Ковариация E[H[k]H*[k+d]] = sum_i p_i exp(-j*2*pi*d*tau_i/N)
    % согласована с моделью LMMSE (К7 ур.(18)) для непрерывного PDP.
    H = zeros(nSym, N);
    kvec = (0:N-1).';
    for i = 1:numPaths
        z  = gen_jakes_process(nSym, fDnorm);       % nSym x 1, CN(0,1)
        col = exp(-1j*2*pi*kvec*delayS(i)/N).';     % 1 x N
        H  = H + sqrt(p(i)) * bsxfun(@times, z, col);    % nSym x N
    end
    % Нормировка по поднесущим: E|H[k]|^2 ~ 1 (средн. по поднесущим).
    H = H ./ sqrt(mean(abs(H).^2, 2));
    H = H.';                       % перевод в N x nSymbols
    return;
end

% --- (Дискретные задержки) Импульсный отклик: Ncp x nSym --------------
hTime = zeros(Ncp, nSym);
for i = 1:numPaths
    z = gen_jakes_process(nSym, fDnorm);
    hTime(delayS(i)+1, :) = hTime(delayS(i)+1, :) + sqrt(p(i)) * z.';
end

% --- Частотный отклик (неунитарный DFT, E|H|^2 ~ 1) -------------------
hFull = [hTime; zeros(N - Ncp, nSym)];
H     = fft(hFull, N, 1);

end