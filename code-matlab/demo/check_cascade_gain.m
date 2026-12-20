function check_cascade_gain(out)
%CHECK_CASCADE_GAIN Диагностика амплитудной поправки на кадрах confirm.
% out — папка опыта run_paired_study(1500,'confirm').
s=load(fullfile(out,'paired.mat'));
assert(isequal(s.grid,[16 8 .005 2 1 1 1 0]) && strcmp(s.methods{5},'cascade_cov'));
state=rng; restore=onCleanup(@() rng(state));
c=cfg_default(); c.nSymbols=150; c.continuousDelay=true;
c.numPaths=4; c.fDnorm=.005; c.tauRmsSamples=1;
N=64; L=150; snr=10^1.6;
p=comb_indices(N,8); d=setdiff(1:N,p);
R=numel(s.seeds);
radii=[0 1 2 4];
% Режимы: исходный каскад, только масштаб, уточнённый, 2D.
models=cell(4,3);
scales=zeros(N,4);
for k=1:4
    names={'cascade','cascade_cov','wiener2d'};
    for j=1:3
        models{k,j}=prepare_estimator(names{j},p,1:N,1/N,snr,.005,radii(k));
    end
    scales(:,k)=sum(models{k,2}.wt,2)/sum(models{k,1}.wt);
end
assert(all(scales>0,'all'));
nmse=zeros(R,4,4,2); errors=zeros(size(nmse));
changes=zeros(R,4);
positions={1:L,5:146};
for r=1:R
    rng(s.seeds(r),'twister');
    tx=randi([0 1],2*numel(d),L);
    X=zeros(N,L); X(d,:)=mod_map(tx,4);
    [X,idx,Xp]=pilot_insert(X,numel(p),4,p);
    noise=(randn(N,L)+1i*randn(N,L))/sqrt(2*snr);
    H=channel_gen_fading(c);
    Y=H.*X+noise;
    Hp=est_ls_pilot(Y,Xp,idx);
    for k=1:4
        E{1}=apply_estimator(models{k,1},Hp);
        E{2}=E{1}.*scales(:,k);
        E{3}=apply_estimator(models{k,2},Hp);
        E{4}=apply_estimator(models{k,3},Hp);
        for j=1:4
            rx=demod_map(equalize_mmse(Y(d,:),E{j}(d,:),1/snr),4);
            if j==1, baseRx=rx; end
            if j==2, assert(isequal(baseRx,rx)); end
            if j==3, changes(r,k)=nnz(rx~=baseRx); end
            for z=1:2
                ix=positions{z};
                nmse(r,j,k,z)=calc_nmse(H(d,ix),E{j}(d,ix));
                errors(r,j,k,z)=nnz(tx(:,ix)~=rx(:,ix));
            end
        end
    end
end
assert(max(abs(nmse(:,[1 3 4],3,1)-s.nmse(:,[2 5 3],1)),[],'all')<1e-10);
assert(isequal(errors(:,[1 3 4],3,1),s.errors(:,[2 5 3],1)));
methods={'cascade','scale_only','cascade_cov','wiener2d'};
save(fullfile(out,'gain.mat'),'methods','radii','positions','nmse','errors','changes','scales');
for k=1:4
    fprintf('w=%d gain=[%.6f %.6f] changed=%d\n',radii(k),min(scales(d,k)),max(scales(d,k)),sum(changes(:,k)));
    for z=1:2
        fprintf('region %d NMSE %s errors %s\n',z,mat2str(mean(nmse(:,:,k,z)),9),mat2str(sum(errors(:,:,k,z))));
    end
end
end
