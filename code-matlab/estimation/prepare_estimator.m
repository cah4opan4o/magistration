function model = prepare_estimator(method,pilotIdx,targetIdx,tauRmsNorm,snrLinear,fDnorm,winTime,beta)
%PREPARE_ESTIMATOR Веса для повторной обработки кадров в apply_estimator.
% method: lmmse, cascade, cascade_cov, wiener2d. Индексы пилотов и целей с единицы.
% tauRmsNorm = задержка в отсчётах / N, snrLinear = Es/N0 в линейной шкале.
% fDnorm = fDmax*Tsym, winTime — радиус окна в символах. beta=1 для пилотов.
% При изменении любого параметра подготовьте новую модель.
if nargin<8, beta=1; end
method=validatestring(method,{'lmmse','cascade','cascade_cov','wiener2d'});
validateattributes(pilotIdx,{'numeric'},{'vector','integer','positive','nonempty'});
validateattributes(targetIdx,{'numeric'},{'vector','integer','positive','nonempty'});
validateattributes(tauRmsNorm,{'numeric'},{'scalar','real','finite','nonnegative'});
validateattributes(snrLinear,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(fDnorm,{'numeric'},{'scalar','real','finite','nonnegative'});
validateattributes(winTime,{'numeric'},{'scalar','integer','nonnegative'});
validateattributes(beta,{'numeric'},{'scalar','real','finite','positive'});
P=numel(pilotIdx);
assert(numel(unique(pilotIdx))==P,'Пилоты должны быть уникальны.');
if strcmp(method,'lmmse'), winTime=0; end
if strcmp(method,'wiener2d') && beta~=1
    error('Для 2D-Wiener поддерживаются только единичные пилоты.');
end
model=struct('method',method,'pilotIdx',pilotIdx(:),'targetIdx',targetIdx(:), ...
    'tauRmsNorm',tauRmsNorm,'snrLinear',snrLinear,'fDnorm',fDnorm, ...
    'winTime',winTime,'beta',beta);
N=max([pilotIdx(:);targetIdx(:)]);
Rpp=channel_cov_freq(N,tauRmsNorm,'idx',pilotIdx);
Rap=channel_cov_freq(N,tauRmsNorm,'targetIdx',targetIdx,'pilotIdx',pilotIdx);
snrLinear=max(snrLinear,eps);
if ~strcmp(method,'wiener2d')
    model.W=Rap/(Rpp+(beta/snrLinear)*eye(P));
    if strcmp(method,'lmmse'), return; end
end
offsets=(-winTime:winTime).';
T=numel(offsets);
Rt=channel_cov_time(fDnorm,'idx',offsets);
rt=Rt(:,winTime+1);
if strcmp(method,'cascade')
    model.wt=(Rt+eye(T)/snrLinear)\rt;
elseif strcmp(method,'cascade_cov')
    % Уравнение (46) дайджеста для одной строки W на целевую поднесущую.
    % u — мощность полезной части, v — шума. При частотном LMMSE
    % E[H_k conj(Hf_k)] = u+v. Весам соответствует система T x T.
    W=model.W;
    u=real(sum((W*Rpp).*conj(W),2));
    v=(beta/snrLinear)*sum(abs(W).^2,2);
    % Все системы имеют общие собственные векторы Rt. Для N целей
    % достаточно одного разложения и N диагональных решений.
    [V,D]=eig(Rt,'vector');
    denom=u*max(D,0).'+v;
    denom(denom==0)=1; % нулевой частотный выход не несёт информации
    model.wt=(((u+v)./denom).*(rt.'*V))*V.';
else
    % Блоки столбцов идут от самого раннего символа к самому позднему.
    Phi=kron(Rt,Rpp)+eye(P*T)/snrLinear;
    model.W=kron(rt.',Rap)/Phi;
end
end
