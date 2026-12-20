function test_receiver
%TEST_RECEIVER Контрольные примеры без GUI и записи файлов.
state = rng;
restore = onCleanup(@() rng(state));
rng(42);
for M=[2 4 16]
    b=randi([0 1],64*log2(M),20);
    X=mod_map(b,M);
    Y=ofdm_demodulate(ofdm_modulate(X,16),16,64);
    assert(max(abs(Y-X),[],'all')<1e-12 && isequal(b,demod_map(Y,M)));
end
for p={[1 3 5],[1 2 5 8]}
    k=p{1};
    for degree=0:2
        y=interp_quad(k(:).^degree,k,k(end));
        assert(norm(y-(1:k(end))'.^degree)<1e-11);
    end
end
expect_failure(@() interp_fir([1;1;1],[1 3 5],5,1));
expect_failure(@() pilot_insert(zeros(8,1),2,4,[2 2]));
expect_failure(@() comb_indices(64,7));
expect_failure(@() calc_ber([0;1],1));
expect_failure(@() est_2d_wiener(ones(2,4),[1 3],.005,.01,10));
expect_failure(@() est_cascade_2x1d(ones(2,4),[1 3],.005,.01,10,1));
c=cfg_default();
assert(delay_samples(c)==1);
c.tauRmsSec=1e-6; c.sampleRateHz=2e6;
assert(delay_samples(c)==2);
c=cfg_default(); c.nSymbols=150;
H=channel_gen_fading(c);
assert(norm(H-H(1,:),'fro')>1);
for nPaths=[1 3]
    for fd=[0 .2]
        check_ici(nPaths,fd)
    end
end
rng(42);
for L=[150 300]
    for fd=[.001 .005 .01]
        z=zeros(L,500);
        for r=1:size(z,2), z(:,r)=gen_jakes_process(L,fd); end
        for lag=[0 1 50]
            observed=mean(real(z(1:end-lag,:).*conj(z(1+lag:end,:))),1);
            ref=besselj(0,2*pi*fd*lag);
            se=std(observed)/sqrt(numel(observed));
            fprintf('Jakes L=%d fd=%g lag=%d R=%.4f target=%.4f SE=%.4f\n',L,fd,lag,mean(observed),ref,se);
            assert(abs(mean(observed)-ref)<5*se+1e-10);
        end
    end
end
disp('PASS test_receiver');
end

function check_ici(P,fd)
% Независимый расчёт во времени с теми же задержками и фазами.
c=cfg_default(); c.N=16; c.Ncp=4; c.nSymbols=8; c.fDnorm=fd; c.numPaths=P;
N=c.N; L=c.nSymbols; stride=N+c.Ncp;
rng(42); [C,H]=channel_gen_tv(c);
rng(42); d=mod(-log(rand(P,1)),c.Ncp);
g=zeros(N,L,P);
for i=1:P
    samples=reshape(gen_jakes_process(L*stride,fd/stride),stride,L);
    g(:,:,i)=samples(c.Ncp+1:end,:);
end
X=randn(N,L)+1i*randn(N,L);
y=zeros(N,L); h=zeros(N,L);
for i=1:P
    phase=exp(-2i*pi*(0:N-1)'*d(i)/N);
    y=y+g(:,:,i).*ifft(X.*phase);
    h=h+phase*mean(g(:,:,i),1);
end
ref=fft(y)./sqrt(mean(abs(h).^2,1));
actual=channel_apply_ici(C,X,N,c.Ncp);
err=norm(actual-ref,'fro')/norm(ref,'fro');
fprintf('ICI P=%d fd=%g error=%.3g\n',P,fd,err);
assert(err<1e-10);
if fd==0, assert(norm(actual-H.*X,'fro')<1e-10); end
end

function expect_failure(f)
try
    f();
catch
    return
end
error('Ожидался отказ при некорректном входе.');
end
