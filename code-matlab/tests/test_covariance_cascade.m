function test_covariance_cascade
%TEST_COVARIANCE_CASCADE Прямой расчёт по (46) без общей диагонализации.
state=rng; restore=onCleanup(@() rng(state));
rng(25000);
worst=0; count=0;
for P=[4 8 16]
    p=comb_indices(64,P);
    a=[1 4 17 64];
    for w=[0 1 2 4]
        T=2*w+1;
        for params=[0 .005 1 1;16 .005 1 1;24 .08 4 1;8 0 0 1;12 .02 .5 17/9].'
            s=10^(params(1)/10); fd=params(2); tau=params(3)/64; beta=params(4);
            model=prepare_estimator('cascade_cov',p,a,tau,s,fd,w,beta);
            Rt=channel_cov_time(fd,'idx',-w:w);
            Rpp=channel_cov_freq(64,tau,'idx',p);
            Rap=channel_cov_freq(64,tau,'pilotIdx',p,'targetIdx',a);
            Phi=kron(Rt,Rpp)+(beta/s)*eye(T*P);
            theta=kron(Rt(w+1,:),Rap);
            Hp=(randn(P,T+8)+1i*randn(P,T+8))/sqrt(2);
            y=apply_estimator(model,Hp);
            for k=1:numel(a)
                A=kron(eye(T),model.W(k,:));
                wt=(theta(k,:)*A')/(A*Phi*A');
                ref=zeros(1,9);
                for m=1:9
                    ref(m)=wt*A*reshape(Hp(:,m:m+T-1),[],1);
                end
                ref=ref([ones(1,w),1:9,9*ones(1,w)]);
                err=max(abs(y(k,:)-ref))/max(abs(ref));
                assert(err<1e-10);
                worst=max(worst,err); count=count+1;
            end
            if w==0
                assert(norm(y-model.W*Hp,'fro')<1e-10);
            end
        end
    end
end
fprintf('PASS covariance tests=%d max=%.4g\n',count,worst);
end
