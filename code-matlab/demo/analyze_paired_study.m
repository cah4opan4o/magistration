function analyze_paired_study(out)
%ANALYZE_PAIRED_STUDY Проверка агрегатов, парные контрасты и замер затрат.
% out — папка, возвращённая run_paired_study.
s=load(fullfile(out,'paired.mat'));
t=readtable(fullfile(out,'comparison.csv'));
R=numel(s.seeds); J=numel(s.methods);
assert(numel(unique(s.seeds))==R && height(t)==J*size(s.grid,1));
assert(all(s.bits==2*(64-s.grid(:,2))*150));
assert(all(s.errors>=0,'all') && all(s.errors==fix(s.errors),'all'));
assert(all(s.errors<=reshape(s.bits,1,1,[]),'all'));
assert(all(s.nmse>=0,'all') && all(isfinite(s.nmse),'all'));
z=betaincinv(.05,(R-1)/2,.5);
k=sqrt((R-1)*(1/z-1)/R);
pairs=nchoosek(1:J,2);
data=[];
for i=1:size(s.grid,1)
    rows=t(t.caseId==i,:);
    assert(isequal(rows.methodId,(1:J).') && isequal(rows.method,s.methods(:)));
    assert(max(abs(rows.nmse-mean(s.nmse(:,:,i),1).'))<1e-12);
    assert(isequal(rows.errors,sum(s.errors(:,:,i),1).') && all(rows.bits==s.bits(i)*R));
    assert(max(abs(rows.ber-rows.errors./rows.bits))<1e-12);
    for j=1:size(pairs,1)
        a=pairs(j,1); b=pairs(j,2);
        dm=s.nmse(:,a,i)-s.nmse(:,b,i);
        de=(s.errors(:,a,i)-s.errors(:,b,i))/s.bits(i);
        data(end+1,:)=[i a b interval(dm,k) interval(de,k)];
        if b==3
            assert(max(abs(data(end,4:9)-rows{a,15:20}))<1e-12);
        elseif a==3
            assert(max(abs(-data(end,[4 6 5 7 9 8])-rows{b,15:20}))<1e-12);
        end
    end
end
names={'caseId','first','second','delta','low','high','deltaBer','lowBer','highBer'};
writetable(array2table(data,'VariableNames',names),fullfile(out,'contrasts.csv'));
% Изменение относительно согласованной настройки, одинаковые наблюдения.
data=zeros(0,9);
for i=find(any(s.grid(:,6:7)~=1,2)).'
    for j=1:J
        data(end+1,:)=[i j 1 interval(s.nmse(:,j,i)-s.nmse(:,j,1),k) ...
            interval((s.errors(:,j,i)-s.errors(:,j,1))/s.bits(i),k)];
    end
end
names(2:3)={'methodId','referenceCase'};
writetable(array2table(data,'VariableNames',names),fullfile(out,'mismatch.csv'));
disp('PASS aggregate checks');
% Полная стоимость одного вызова с подготовкой весов для каждого метода.
state=rng; restore=onCleanup(@() rng(state));
rng(24001);
settings=unique(s.grid(:,[2 4]),'rows');
times=zeros(size(settings,1),J,21);
cost=[];
for i=1:size(settings,1)
    P=settings(i,1); w=settings(i,2); p=comb_indices(64,P);
    Hp=(randn(P,150)+1i*randn(P,150))/sqrt(2);
    for j=1:J
        for n=1:6, H=estimate(j,Hp,p,w,s.methods); end
    end
    for r=1:21
        for j=randperm(J)
            start=tic;
            for n=1:10, H=estimate(j,Hp,p,w,s.methods); end
            times(i,j,r)=1e6*toc(start)/10;
        end
    end
    for j=1:J
        v=sort(squeeze(times(i,j,:)));
        cost(end+1,:)=[P,w,j,w*ismember(j,[2 3 5]),v(11),v(6),v(16)];
    end
end
threads=maxNumCompThreads;
matlabVersion=version;
save(fullfile(out,'cost.mat'),'times','settings','threads','matlabVersion');
writetable(array2table(cost,'VariableNames',{'pilots','radius','methodId','lookahead','medianUs','q1','q3'}), ...
    fullfile(out,'cost.csv'));
fprintf('PASS cost %d settings %d threads\n',size(settings,1),threads);
end

function v=interval(x,k)
v=mean(x)+[0 -1 1]*k*std(x);
end

function H=estimate(j,Hp,p,w,methods)
if j==4, m=1; else, m=j; end
model=prepare_estimator(methods{m},p,1:64,1/64,10^1.6,.005,w);
H=apply_estimator(model,Hp);
if j==4
    H=est_robust_fir(H,.02,3/64,10^1.6,'LFIR',12,'K0',16);
end
end
