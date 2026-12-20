function z = gen_jakes_process(nSym,fDnorm,nOver,nOsc)
%GEN_JAKES_PROCESS Сумма синусоид со случайными фазами, столбец nSym x 1.
% Угол равномерен в каждой из nOsc страт [0,pi]. Усреднение по углам
% даёт J0(2*pi*fDnorm*lag). Мощность равна 1 по ансамблю, не по кадру.
% Третий параметр сохраняет совместимость, по умолчанию 4 группы по 6.
if nargin<3 || isempty(nOver), nOver=4; end
if nargin<4, nOsc=6*nOver; end
validateattributes(nOsc,{'numeric'},{'scalar','positive','integer'});
validateattributes(nSym,{'numeric'},{'scalar','positive','integer'});
validateattributes(fDnorm,{'numeric'},{'scalar','real','>=',0,'<',0.5});
theta = pi*((0:nOsc-1)+rand(1,nOsc))/nOsc;
omega = 2*pi*fDnorm*cos(theta);
weights = exp(2i*pi*rand(nOsc,1))/sqrt(nOsc);
z = complex(zeros(nSym,1));
for first = 1:4096:nSym
    idx = first:min(first+4095,nSym);
    z(idx) = exp(1i*((idx-1).'*omega))*weights;
end
end
