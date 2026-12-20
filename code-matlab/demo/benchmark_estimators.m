function results = benchmark_estimators(includeCovariance)
%BENCHMARK_ESTIMATORS Время на кадр и объём весов, без генерации и графики.
% Каждая выборка — среднее время серии вызовов в микросекундах.
% Передайте true для включения каскада по (46) без отдельного старого пути.
if nargin==0, includeCovariance=false; end
state=rng; restore=onCleanup(@() rng(state));
rng(42);
P=8; N=64; L=150; w=2; fd=.005; tau=1/N; snr=10^1.6;
p=comb_indices(N,P); a=1:N;
Hp=(randn(P,L)+1i*randn(P,L))/sqrt(2);
methods={'lmmse','cascade','wiener2d'};
ref={@()est_lmmse(Hp,p,a,tau,snr,1), ...
    @()est_cascade_2x1d(Hp,p,fd,tau,snr,1,'targetIdx',a,'winTime',w), ...
    @()est_2d_wiener(Hp,p,fd,tau,snr,'targetIdx',a,'winTime',w)};
if includeCovariance
    methods{end+1}='cascade_cov';
    ref{end+1}=[];
end
modes={'prepare','apply','full','reference','reuse10','reuse100'};
results.cpu=getenv('PROCESSOR_IDENTIFIER');
if ispc
    results.cpu=winqueryreg('HKEY_LOCAL_MACHINE', ...
        'HARDWARE\DESCRIPTION\System\CentralProcessor\0','ProcessorNameString');
end
results.threads=maxNumCompThreads;
results.version=version;
results.methods=methods;
results.modes=modes;
results.iterations=[10 100 10 10 5 1];
results.samplesUs=nan(numel(methods),numel(modes),21);
results.weightBytes=zeros(numel(methods),1);
fprintf('CPU=%s threads=%d MATLAB=%s\n',results.cpu,results.threads,version);
for j=1:numel(methods)
    prepare=@()prepare_estimator(methods{j},p,a,tau,snr,fd,w);
    model=prepare();
    W=model.W; wt=[];
    if isfield(model,'wt'), wt=model.wt; end
    vars=whos('W','wt');
    results.weightBytes(j)=sum([vars.bytes]);
    jobs={prepare,@()apply_estimator(model,Hp),@()apply_estimator(prepare(),Hp),ref{j}, ...
        @()process_frames(prepare,Hp,10),@()process_frames(prepare,Hp,100)};
    active=find(~cellfun(@isempty,jobs));
    for k=active
        for i=1:8, tmp=jobs{k}(); end
    end
    for r=1:21
        for k=active(randperm(numel(active)))
            job=jobs{k};
            n=results.iterations(k);
            start=tic;
            for i=1:n, tmp=job(); end
            results.samplesUs(j,k,r)=1e6*toc(start)/n;
        end
    end
    fprintf('%s bytes=%d\n',methods{j},results.weightBytes(j));
    for k=active
        t=sort(squeeze(results.samplesUs(j,k,:)));
        fprintf('%s median %.3f Q1 %.3f Q3 %.3f us\n',modes{k},t(11),t(6),t(16));
    end
end
end

function out=process_frames(prepare,Hp,K)
% Одинаковый буфер входа изолирует расчёт от ввода-вывода.
model=prepare();
for frame=1:K
    out=apply_estimator(model,Hp);
end
end
