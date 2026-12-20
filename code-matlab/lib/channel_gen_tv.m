function [C, diagH, ICIpow] = channel_gen_tv(cfg)
%CHANNEL_GEN_TV  Генерация время-меняющегося канала с внутрисимвольным
%                дрейфом -> матрицы связи C_m[k,k'] (ICI, К6 ур.(7)).
%
%   [C, diagH, ICIpow] = channel_gen_tv(cfg)
%
%   Вход:
%     cfg - struct параметров (см. cfg_default). Используемые поля:
%           N, nSymbols, Ncp, tauRmsSamples, fDnorm, numPaths, continuousDelay.
%           continuousDelay=true (по умолчанию в этом модуле), чтобы частотная
%           ковариация совпадала с моделями LMMSE/2D (К7 ур.(18)).
%
%   Выходы:
%     C     - матрица связи ICI: N x N x nSymbols. Элемент C[m,k,k'] -
%             вклад передающей поднесущей k' в приёмную поднесущую k в
%             символе m. При статичном канале C становится диагональной
%             (необходимая проверка валидности).
%     diagH - диагональный отклик H[m,k] = C[m,k,k] (N x nSymbols).
%             Это «диагональный канал», который используется как эталон
%             NMSE при наличии ICI (см. дайджест, Note к (54)-(56)).
%     ICIpow- вектор ICI-мощности: nSymbols x 1, ICIpow[m] =
%             sum_k sum_{k'~=k} |C[m,k,k']|^2  (полная боковая утечка,
%             сама по себе независимая от X; SIR см. в calc_ici_sir).
%
%   Модель канала (К6 ур.(7), дайджест ур.(7)-(9)):
%     Импульсный отклик меняется ОТ ОТСЧЁТА К ОТСЧЁТУ внутри символа:
%         h_m[n,l] = sum_i sqrt(p_i) gamma_i[m,n] delta(l - tau_i),
%     где gamma_i[m,n] - Jakes-процесс на ВЫБОРОЧНОЙ сетке с нормированным
%     допплером fDnorm/(N+Ncp) (N отсчётов в символе): r[dn] = J0(2*pi*fDnorm*dn/(N+Ncp)).
%     При приёме (унитарный DFT, К6 ур.(8)):
%         Y_m[k] = sum_{k'} C_m[k,k'] X_m[k'] + W_m[k],
%         C_m[k,k'] = (1/N) sum_{n} sum_{l} h_m[n,l]
%                     * exp(-j*2*pi*k'*l/N) * exp(j*2*pi*(k'-k)*n/N).   (7)
%     Для статичного h_m[n,l]=h[l] получаем C_m[k,k']=H[k'] delta(k,k') -
%     диагональность (нет ICI), что подтверждает корректность (7).
%
%   Реализация (эффективно, без хранения полного h[n,l]):
%     Hf[k',n] = sum_l h[n,l] exp(-j2pi k' l / N)   (FFT CIR по каждому отсчёту)
%     A[k',n]  = Hf[k',n] exp(j2pi k' n / N)
%     C[k,k']  = (1/N) sum_n A[k',n] exp(-j2pi k n / N)  = fft(A.',[],1)/N.
%
%   Соответствие источников:
%     - (7): C_m[k,k'] и полная модель Y=СX+W                [К6]
%     - (8)-(9): диагональный H и ICI                         [К6]
%     - Jakes-корреляция лучей [К3 ур.(47)], эксп. PDP [К7 ур.(18)].
%
%   Пример:
%     cfg = cfg_default(); cfg.fDnorm = 0.1;
%     [C, Hd, ip] = channel_gen_tv(cfg);

% ---------------------------------------------------------------
% Параметры
% ---------------------------------------------------------------
N    = cfg.N;
nSym = cfg.nSymbols;
Ncp  = cfg.Ncp;
tauRms = delay_samples(cfg);
fDnorm = 1e-3;          if isfield(cfg,'fDnorm'), fDnorm=cfg.fDnorm; end
numPaths = 4;           if isfield(cfg,'numPaths'), numPaths=cfg.numPaths; end

if fDnorm < 0 || fDnorm >= 0.5
    error('CHANNEL_GEN_TV: fDnorm=%g должно быть в [0,0.5).', fDnorm);
end

% ---------------------------------------------------------------
% Задержки и мощности (непрерывный экспоненциальный PDP, как в Этапах 4-5)
% ---------------------------------------------------------------
delayS = mod(-tauRms * log(rand(numPaths, 1)), Ncp);
p      = ones(1, numPaths);
p      = p / sum(p);
sp     = sqrt(p(:));                       % numPaths x 1

% ---------------------------------------------------------------
% Выборочные Jakes-лучи gamma_i[m,n] (длина nSym*(N+Ncp), шаг fDnorm/(N+Ncp))
% ---------------------------------------------------------------
% fDnorm относится к периоду с CP. Между блоками пропускаем CP.
stride = N+Ncp;
fDs = fDnorm / stride;
GammaAll = zeros(numPaths, nSym * stride);
for i = 1:numPaths
    GammaAll(i,:) = gen_jakes_process(nSym * stride, fDs).';
end

% ---------------------------------------------------------------
% Построение C[k,k'] для каждого символа (К6 ур.(7))
% ---------------------------------------------------------------
C = zeros(N, N, nSym);
kvec = (0:N-1);                            % индексы поднесущих
for m = 1:nSym
    seg = (m-1)*stride + Ncp + (1:N);       % отсчёты полезной части символа m
    % h[l,n]: размер L x N. Строим через лучевые вклады на позициях tau_i.
    % Hf[k',n] = sum_i sqrt(p_i) gamma_i[m,n] exp(-j2pi k' tau_i / N).
    Hf = zeros(N, N);
    for i = 1:numPaths
        g = GammaAll(i, seg);              % 1 x N (отсчёты символа)
        ph = exp(-1j * 2*pi * kvec * delayS(i) / N).';   % N x 1 (по k')
        Hf = Hf + sp(i) * (ph * g);        % N x N (k' x n)
    end
    % A[k',n] = Hf[k',n] * exp(j2pi k' n / N)
    A = Hf .* exp(1j * 2 * pi * kvec.' * (0:N-1) / N);      % N x N
    Ck = fft(A.', [], 1) / N;              % k x k'  (rows=приём, cols=передача)
    C(:,:,m) = Ck; % FFT по времени уже даёт выходные частоты по строкам.
end

% ---------------------------------------------------------------
% Диагональный отклик, ICI-мощность и нормировка мощности
% ---------------------------------------------------------------
diagH = zeros(N, nSym);
ICIpow = zeros(nSym, 1);
for m = 1:nSym
    Cm = C(:,:,m);
    d  = diag(Cm);
    % Нормировка мощности на символ: средняя |H_diag|^2 по поднесущим = 1,
    % согласовано с channel_gen_fading (единичная энергия канала). SIR не
    % меняется (масштаб сокращается в Psig/Pici).
    sc = sqrt(mean(abs(d).^2));
    if sc <= 0, sc = eps; end
    Cm = Cm / sc;
    d  = d / sc;
    C(:,:,m) = Cm;
    diagH(:,m) = d;
    ICIpow(m)  = sum( abs(Cm).^2, 'all' ) - sum( abs(d).^2 );  % внедиагональ
end

end