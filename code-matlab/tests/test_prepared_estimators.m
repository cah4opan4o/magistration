function test_prepared_estimators
%TEST_PREPARED_ESTIMATORS Сверка комплексных оценок без округления до NMSE.
state=rng; restore=onCleanup(@() rng(state));
rng(42);
methods={'lmmse','cascade','wiener2d'};
% P, смещение пилотов, Es/N0 (дБ), w, доплер, задержка (отсчёты).
cases=[8 0 16 2 .005 1;8 0 -11 2 .005 1;8 2 16 2 .005 1; ...
       4 0 16 2 .005 1;16 0 16 2 .005 1;8 0 16 0 .005 1; ...
       8 0 16 1 .005 1;8 0 16 4 .005 1;8 0 16 2 .08 1; ...
       8 0 16 2 .005 4;8 0 0 1 0 0];
for j=1:numel(methods)
    worst=0; count=0;
    for i=1:size(cases,1)
        p=comb_indices(64,cases(i,1))+cases(i,2);
        s=10^(cases(i,3)/10); w=cases(i,4); fd=cases(i,5); tau=cases(i,6)/64;
        for target={1:64,[64 3 19 1]}
            a=target{1};
            model=prepare_estimator(methods{j},p,a,tau,s,fd,w);
            for L=[150,2*w+1,19]
                Hp=(randn(numel(p),L)+1i*randn(numel(p),L))/sqrt(2);
                switch methods{j}
                    case 'lmmse'
                        ref=est_lmmse(Hp,p,a,tau,s,1);
                    case 'cascade'
                        ref=est_cascade_2x1d(Hp,p,fd,tau,s,1,'targetIdx',a,'winTime',w);
                    case 'wiener2d'
                        ref=est_2d_wiener(Hp,p,fd,tau,s,'targetIdx',a,'winTime',w);
                end
                out=apply_estimator(model,Hp);
                assert(isequal(size(out),size(ref)));
                err=max(abs(out(:)-ref(:)))/max(max(abs(ref(:))),eps);
                assert(err<1e-10,'%s, case %d, L=%d, error %.3g',methods{j},i,L,err);
                worst=max(worst,err);
                count=count+1;
            end
        end
    end
    fprintf('PASS %s checks=%d relative_max=%.4g\n',methods{j},count,worst);
end
end
