function out = run_paired_study(R,study)
%RUN_PAIRED_STUDY Парные сравнения по протоколу 23–24. Строка = один режим.
% R по умолчанию 200. Результаты NMSE и BER хранятся по каждому кадру.
% study: baseline — прежний опыт, covariance — пять методов,
% confirm — только базовая точка с независимыми seed.
if nargin<2, study='baseline'; end
study=validatestring(study,{'baseline','covariance','confirm'});
if nargin==0, R=200; end
validateattributes(R,{'numeric'},{'integer','scalar','>=',2});
state=rng; restore=onCleanup(@() rng(state));
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
base=fullfile(root,'отчёт','результаты','runs');
out=tempname(base);
mkdir(out);
c=cfg_default(); c.N=64; c.Ncp=16; c.M=4; c.nSymbols=150;
c.continuousDelay=true; c.numPaths=4;
methods={'lmmse','cascade','wiener2d','lmmse_fir'};
seedBase=23000;
if ~strcmp(study,'baseline')
    methods{end+1}='cascade_cov';
    seedBase=25000;
end
J=numel(methods);
% Es/N0, пилоты, доплер, радиус, задержка, множители задержки и доплера, модель.
b=[16 8 .005 2 1 1 1 0];
grid=b;
axesGrid={0:4:24,[4 16],[.001 .02 .04 .08],[0 1 4],[.5 2 4],[.5 2],[.5 2]};
for j=1:numel(axesGrid)
    for value=axesGrid{j}
        if value==b(j), continue; end
        row=b; row(j)=value;
        grid(end+1,:)=row;
    end
end
% 1 = диагональ быстрой модели; 2 = полная матрица.
for fd=[.02 .08]
    for mode=1:2
        row=b; row([3 8])=[fd mode]; grid(end+1,:)=row;
    end
end
if strcmp(study,'confirm')
    grid=b;
    seedBase=26000;
end
fields={'snrDb','pilots','fd','radius','tau','tauFactor','fdFactor','model'};
S=size(grid,1); N=c.N; L=c.nSymbols;
nmse=zeros(R,J,S); errors=zeros(R,J,S); bits=zeros(S,1);
seeds=seedBase+(1:R);
for i=1:S
    v=grid(i,:); snr=10^(v(1)/10); p=comb_indices(N,v(2)); d=setdiff(1:N,p);
    c.fDnorm=v(3); c.tauRmsSamples=v(5); c.numPilots=v(2);
    for j=[1:3 5:J]
        weights{j}=prepare_estimator(methods{j},p,1:N,v(5)*v(6)/N,snr,v(3)*v(7),v(4));
    end
    for r=1:R
        rng(seeds(r),'twister');
        tx=randi([0 1],2*numel(d),L);
        X=zeros(N,L); X(d,:)=mod_map(tx,c.M);
        [X,idx,Xp]=pilot_insert(X,numel(p),c.M,p);
        noise=(randn(N,L)+1i*randn(N,L))/sqrt(2*snr);
        if v(8)==0
            H=channel_gen_fading(c);
        else
            [C,H]=channel_gen_tv(c);
        end
        if v(8)==2
            Y=channel_apply_ici(C,X,N,c.Ncp)+noise;
        else
            Y=H.*X+noise;
        end
        Hp=est_ls_pilot(Y,Xp,idx);
        for j=1:J
            if j~=4
                E=apply_estimator(weights{j},Hp);
                if j==1, Href=E; end
            else
                E=est_robust_fir(Href,.02,3/N,snr,'LFIR',12,'K0',16);
            end
            nmse(r,j,i)=calc_nmse(H(d,:),E(d,:));
            rx=demod_map(equalize_mmse(Y(d,:),E(d,:),1/snr),c.M);
            [~,errors(r,j,i),bits(i)]=calc_ber(tx,rx);
        end
    end
    fprintf('case %d/%d mean NMSE %s\n',i,S,mat2str(mean(nmse(:,:,i),1),6));
end
assert(all(isfinite(nmse(:))) && all(bits>0));
matlabVersion=version;
save(fullfile(out,'paired.mat'),'seeds','grid','fields','methods','nmse','errors','bits','matlabVersion');
% Интервалы для каждого метода относительно 2D и для контраста ICI.
z=betaincinv(.05,(R-1)/2,.5);
crit=sqrt((R-1)*(1/z-1));
summary=zeros(S*J,20);
for i=1:S
    for j=1:J
        m=nmse(:,j,i); e=errors(:,j,i);
        summary((i-1)*J+j,:)=[i,j,grid(i,:),mean(m),sum(e),R*bits(i),mean(e)/bits(i), ...
            paired_ci(m-nmse(:,3,i),crit),paired_ci((e-errors(:,3,i))/bits(i),crit)];
    end
end
names=[{'caseId','methodId'},fields,{'nmse','errors','bits','ber','delta','low','high','deltaBer','lowBer','highBer'}];
tab=array2table(summary,'VariableNames',names);
tab.method=reshape(methods(tab.methodId),[],1);
writetable(tab,fullfile(out,'comparison.csv'));
ici=zeros(0,8);
for i=find(grid(:,8)==2).'
    assert(isequal(grid(i,1:7),grid(i-1,1:7)) && grid(i-1,8)==1);
    for j=1:J
        ici(end+1,:)=[grid(i,3),j,paired_ci(nmse(:,j,i)-nmse(:,j,i-1),crit), ...
            paired_ci((errors(:,j,i)-errors(:,j,i-1))/bits(i),crit)];
    end
end
writetable(array2table(ici,'VariableNames',{'fd','methodId','delta','low','high','deltaBer','lowBer','highBer'}), ...
    fullfile(out,'ici.csv'));
fprintf('PASS paired frames=%d cases=%d\n',R,S);
disp(out)
end

function row=paired_ci(x,crit)
mu=mean(x); half=crit*std(x)/sqrt(numel(x));
row=[mu mu-half mu+half];
end
