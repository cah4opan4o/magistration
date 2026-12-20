function H = apply_estimator(model,Hp)
%APPLY_ESTIMATOR Hp — LS на пилотах P x L в порядке model.pilotIdx.
% H — оценки на model.targetIdx для всех L символов с копированием краёв.
P=numel(model.pilotIdx);
L=size(Hp,2);
w=model.winTime;
T=2*w+1;
assert(ismatrix(Hp) && size(Hp,1)==P,'Число строк не совпадает с сеткой пилотов.');
assert(L>=T,'Число символов меньше длины окна фильтра.');
M=L-T+1;
switch model.method
    case 'lmmse'
        H=model.W*Hp;
        return
    case 'cascade'
        Hf=model.W*Hp;
        % Свёртка разворачивает ядро. Возвращаем исходный порядок весов.
        mid=conv2(Hf,flipud(model.wt).','valid');
    case 'cascade_cov'
        Hf=model.W*Hp;
        mid=model.wt(:,1).*Hf(:,1:M);
        for t=2:T
            mid=mid+model.wt(:,t).*Hf(:,t:t+M-1);
        end
    case 'wiener2d'
        windows=zeros(P*T,M,'like',Hp);
        for t=1:T
            windows((t-1)*P+(1:P),:)=Hp(:,t:t+M-1);
        end
        mid=model.W*windows;
    otherwise
        error('Неизвестный метод оценки.');
end
if w==0
    H=mid;
else
    H=mid(:,[ones(1,w),1:M,repmat(M,1,w)]);
end
end
