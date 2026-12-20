function check_covariance
%CHECK_COVARIANCE Сопоставление Rpp, Rap до и после покадровой нормировки.
state=rng; restore=onCleanup(@() rng(state));
rng(42);
c=cfg_default(); c.continuousDelay=true; c.nSymbols=1;
p=comb_indices(c.N,c.numPilots);
for tau=[1 4 8]
    c.tauRmsSamples=tau;
    R=channel_cov_freq(c.N,tau/c.N);
    H=zeros(c.N,3000);
    for r=1:size(H,2), H(:,r)=channel_gen_fading(c); end
    for normalize=[false true]
        Z=H;
        if normalize, Z=Z./sqrt(mean(abs(Z).^2,1)); end
        E=Z*Z'/size(Z,2)-R;
        fprintf('cov tau=%g normalized=%d Rpp=%.4f Rap=%.4f\n',tau,normalize, ...
            norm(E(p,p),'fro')/norm(R(p,p),'fro'),norm(E(:,p),'fro')/norm(R(:,p),'fro'));
    end
end
end
