function results = compare_windows
%COMPARE_WINDOWS Сравнение на тех же кадрах, что в блоке A контрольного опыта.
% Для каждого w оцениваем весь кадр и общие внутренние символы 5:146.
state=rng; restore=onCleanup(@() rng(state));
rng(42);
c=cfg_default(); c.nSymbols=150; c.continuousDelay=true;
N=c.N; L=c.nSymbols; R=20;
p=comb_indices(N,c.numPilots);
d=setdiff(1:N,p);
methods={'cascade','wiener2d'};
radii=[0 1 2 4];
positions={1:L,(1+max(radii)):(L-max(radii))};
snr=10^(16/10);
models=cell(2,4);
for j=1:2
    for k=1:4
        models{j,k}=prepare_estimator(methods{j},p,1:N,delay_samples(c)/N,snr,c.fDnorm,radii(k));
    end
end
nmse=zeros(R,2,4,2);
errors=zeros(size(nmse));
bits=zeros(size(nmse));
for r=1:R
    H=channel_gen_fading(c);
    % Разыгрываем биты и шум всех точек в порядке run_stage7.
    for db=0:2:16
        tx=randi([0 1],numel(d)*log2(c.M),L);
        noise=(randn(N+c.Ncp,L)+1i*randn(N+c.Ncp,L))*sqrt(1/(2*10^(db/10)));
    end
    X=zeros(N,L); X(d,:)=mod_map(tx,c.M);
    [X,idx,Xp]=pilot_insert(X,c.numPilots,c.M,p);
    y=channel_multipath(ofdm_modulate(X,c.Ncp),H,N,c.Ncp);
    Y=ofdm_demodulate(y+noise,c.Ncp,N);
    Hp=est_ls_pilot(Y,Xp,idx);
    for j=1:2
        for k=1:4
            est=apply_estimator(models{j,k},Hp);
            rx=demod_map(equalize_mmse(Y(d,:),est(d,:),1/snr),c.M);
            for z=1:2
                ix=positions{z};
                nmse(r,j,k,z)=calc_nmse(H(d,ix),est(d,ix));
                [~,errors(r,j,k,z),bits(r,j,k,z)]=calc_ber(tx(:,ix),rx(:,ix));
            end
        end
    end
end
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
ref=load(fullfile(root,'отчёт','результаты','runs','stage7_0_16dB_R20_8a8ea4ef','nmse_snr.mat'));
for j=1:2
    row=find(strcmp(ref.methods,methods{j}));
    assert(isscalar(row) && max(abs(nmse(:,j,3,1)-squeeze(ref.nmseRuns(row,end,:))))<1e-10);
    assert(sum(errors(:,j,3,1))==ref.accA(row,1,end) && sum(bits(:,j,3,1))==ref.accA(row,2,end));
end
results=struct('cfg',c,'seed',42,'snrDb',16,'methods',{methods},'radii',radii, ...
    'positions',{positions},'nmse',nmse,'errors',errors,'bits',bits);
for j=1:2
    for k=1:4
        fprintf('%s w=%d',methods{j},radii(k));
        for z=1:2
            ne=sum(errors(:,j,k,z)); nb=sum(bits(:,j,k,z));
            fprintf(' | %.7f %d/%d %.6f',mean(nmse(:,j,k,z)),ne,nb,ne/nb);
        end
        fprintf('\n');
    end
end
end
