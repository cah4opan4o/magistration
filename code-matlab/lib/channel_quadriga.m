function [H, info] = channel_quadriga(varargin)
%CHANNEL_QUADRIGA  Генерация канала через QuaDRiGa (отдельный модуль, Этап 8).
%
%   H = channel_quadriga()
%   [H, info] = channel_quadriga('fc', 2.0e9, 'bw', 20e6, ...
%                                'scenario','3GPP_38.901_UMa_LOS', 'speed', 5, ...
%                                'nSymbols', 200, 'seed', 1)
%
%   Возвращает ЧАСТОТНЫЙ ОТКЛИК канала, совместимый с трактом оценки проекта:
%     H - матрица N x nSymbols (поднесущие x время), E|H|^2 = 1 (норм. по тонам).
%   Канал построен путём перевода CIR QuaDRiGa (coeff/delay) в область
%   задержек с ПОДКЛЮЧЕНИЕМ окна CP (пути за пределами [0, Ncp) отбрасываются,
%   что соответствует допущению "без ISI" классической OFDM-обработки).
%
%   Физический масштаб задаётся полосой bw (Гц):
%     Tsample = 1/bw, Tsym = (N+Ncp)*Tsample, CP_sec = Ncp*Tsample.
%   Задержка QuaDRiGa (c) -> отсчёт: l = round(delay_s / Tsample).
%
%   Выход info (для согласованных оценщиков):
%     info.tauRms_sec    - RMS задержка по путям в окне CP (с)
%     info.tauRms_samples- то же в отсчётах  (для tauRmsNorm = ./N)
%     info.fd_hz         - допплер, расчитанный из скорости (Гц), fc*v/c0
%     info.fd_norm       - нормированный допплер fD*Tsym (=fd_hz*Tsym)
%     info.maxDelay_sec  - макс. задержка в окне (с)
%     info.nPathsUsed    - сколько путей попало в окно CP
%     info.scenario      - имя сценария QuaDRiGa
%     info.nSnapshots    - число сгенерированных снапшотов
%
%   Источники:
%     [Q] QuaDRiGa - QUAsi Deterministic RadIo channel GenerAtor (Fraunhofer HHI).
%         Интеграция: перевод непрерывных coeff/delay QuaDRiGa в отсчётный CIR
%         с окном CP, согласованным с форматом H (N x nSym) проекта.
%
%   Пример:
%     cfg = cfg_default();
%     [H, info] = channel_quadriga('scenario','WINNER_UMi_B1_NLOS', ...
%                                  'nSymbols', 300, 'speed', 6, 'bw', 40e6);

% ---------------------------------------------------------------------
% 1. Параметры по умолчанию
% ---------------------------------------------------------------------
C0        = 299792458.0;
fc        = 2.0e9;      % несущая, Гц
bw        = 20e6;       % полоса, Гц
N         = 64;
Ncp       = 16;
nSymbols  = 200;
scenario  = '3GPP_38.901_UMa_LOS';
speed     = 5;          % скорость терминала, м/с
seed      = 1;
trackLen  = [];         % длина трека, м (auto = nSymbols*lambda*speed... )
sampleDensity = 2.5;

for i = 1:2:length(varargin)
    switch varargin{i}
        case 'fc',               fc        = varargin{i+1};
        case 'bw',               bw        = varargin{i+1};
        case 'N',                N         = varargin{i+1};
        case 'Ncp',              Ncp       = varargin{i+1};
        case 'nSymbols',         nSymbols  = varargin{i+1};
        case 'scenario',         scenario  = varargin{i+1};
        case 'speed',            speed     = varargin{i+1};
        case 'seed',             seed      = varargin{i+1};
        case 'trackLen',         trackLen  = varargin{i+1};
        case 'sampleDensity',    sampleDensity = varargin{i+1};
        otherwise, error('CHANNEL_QUADRIGA: неизвестный параметр %s.', varargin{i});
    end
end

Tsample = 1/bw;
initialState = rng;
restore = onCleanup(@() rng(initialState));
rng(seed);
Tsym    = (N+Ncp)*Tsample;
CP_sec  = Ncp*Tsample;

% Физическая длина трека: скорость за nSymbols символов.
if isempty(trackLen)
    trackLen = speed * (nSymbols-1) * Tsym;   % метров, если скорость задана в м/с
end

% Допплер по скорости.
fd_hz  = fc*speed/C0;
fd_norm = fd_hz * Tsym;

% ---------------------------------------------------------------------
% 2. Построение QuaDRiGa layout/track
% ---------------------------------------------------------------------
simpar = qd_simulation_parameters;
simpar.center_frequency  = fc;
simpar.sample_density    = sampleDensity;
simpar.show_progress_bars = 0;

% Layout: 1 Tx (BS), 1 Rx (MS).
l = qd_layout( simpar );
l.tx_position = [0; 0; 25];         % БС
tr = qd_track;
tr.initial_position = [80;0;1.5];
tr.positions = [linspace(0,trackLen,nSymbols); zeros(2,nSymbols)];
tr.calc_orientation;
l.rx_track = tr;
assert(norm(l.rx_position-[80;0;1.5])<1e-8,'Смещение начала траектории.');

l.set_scenario( scenario );

% Генерация CIR без перекрытия сегментов.
[ c, ~ ] = l.get_channels( 1, 0.0, 'linear' );
c = c(1,1);

Coeff = c.coeff;    % [1,1,Path,Snapshot]
Delay = c.delay;    % [Path,Snapshot] (с)

% ---------------------------------------------------------------------
% 3. Перевод CIR QuaDRiGa -> отсчётный CIR в окне CP -> частотный отклик
% ---------------------------------------------------------------------
[~, ~, nPath, nSnap] = size(Coeff);

% Приведение задержек к началу (минимальная задержка -> 0) —
% остаточный фазовый наклон в частотном отклике компенсируется LOS-путём,
% что согласуется с обработкой OFDM на приёмной стороне.
assert(nSnap==nSymbols,'Число снимков QuaDRiGa не соответствует nSymbols.');
info.positions = tr.positions + tr.initial_position;
info.seed = seed;
D = zeros(nPath, nSnap);
for s = 1:nSnap
    D(:,s) = Delay(:, s);
end
D(~isnan(D)) = D(~isnan(D)) - min(D(~isnan(D)));

% Отсчётная позиция каждого пути.
lPos = round( D / Tsample );            % целые отсчёты
inWindow = (lPos >= 0) & (lPos < Ncp) & ~isnan(D);

% Накопление CIR по отсчётам: h[l, snap].
h = zeros(Ncp, nSnap);
nUsed = 0;
for s = 1:nSnap
    for p = 1:nPath
        if inWindow(p,s)
            h(lPos(p,s)+1, s) = h(lPos(p,s)+1, s) + Coeff(1,1,p,s);
            nUsed = nUsed + 1;
        end
    end
end

% Частотный отклик (неунитарный DFT, как в проекте): H = fft(h,N).
hFull = [h; zeros(N-Ncp, nSnap)];
H = fft(hFull, N, 1);                  % N x nSnap

% Нормировка по тонам: средняя мощность |H|^2 ~ 1 (как в проекте).
sc = sqrt( mean( abs(H).^2, 1 ) );   % 1 x nSnap
sc(sc<=0) = eps;
H = H ./ sc;

% ---------------------------------------------------------------------
% 4. Вычисление измеренных параметров для согласованных оценщиков
% ---------------------------------------------------------------------
% Эмпирическая RMS-задержка (по путям в окне CP, средн. по снапшотам).
rmsList = zeros(nSnap,1);
for s = 1:nSnap
    Cs = reshape(Coeff(1,1,:,s), nPath, 1);   % nPath x 1
    Ds = D(:,s);                              % nPath x 1
    sel = ~isnan(Ds) & inWindow(:,s);
    if any(sel)
        pwr = abs(Cs(sel)).^2;                % вектор-столбец
        tt  = Ds(sel);
        t0  = min(tt);
        tt  = tt - t0;
        E  = sum(pwr.*tt)     / sum(pwr);
        E2 = sum(pwr.*tt.^2)  / sum(pwr);
        rmsList(s) = sqrt( max(E2 - E.^2, 0) );
    end
end
rms_med = median( rmsList( rmsList > 0 ) );
% Кусочно: возвращаем медианную (устойчивую) RMS задержку.
tau_rms_sec    = rms_med;
tau_rms_sample = tau_rms_sec / Tsample;

info.tauRms_sec     = tau_rms_sec;
info.tauRms_samples = tau_rms_sample;
info.fd_hz          = fd_hz;
info.fd_norm        = fd_norm;
info.maxDelay_sec   = max( D(inWindow) );
info.maxDelay_sec   = max(info.maxDelay_sec, 0);
info.nPathsUsed     = nUsed;
info.scenario       = scenario;
info.nSnapshots     = nSnap;
info.bw             = bw;
info.fc             = fc;
info.Tsample        = Tsample;
info.Tsym           = Tsym;
info.CP_sec         = CP_sec;

end