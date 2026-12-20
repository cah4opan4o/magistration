function plot_covariance_study(out)
%PLOT_COVARIANCE_STUDY Выигрыш по NMSE и BER для парных кадров одной сетки.
t=readtable(fullfile(out,'comparison.csv'));
cases=t(t.methodId==5 & t.pilots==8 & t.radius==2 & t.tau==1 & t.fd==.005 ...
    & t.model==0 & t.tauFactor==1 & t.fdFactor==1,:);
cases=sortrows(cases,'snrDb');
assert(height(cases)==7,'Нужна полная сетка опыта covariance.');
p=readtable(fullfile(out,'contrasts.csv'));
p=p(p.first==2 & p.second==5,:);
[ok,idx]=ismember(cases.caseId,p.caseId);
assert(all(ok)); p=p(idx,:);
f=figure('Visible','off','Color','white','Position',[10 10 1100 440]);
cleanup=onCleanup(@() close(f));
layout=tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
for k=1:2
    ax=nexttile(layout);
    if k==1
        data=[p.delta p.low p.high];
        label='Снижение NMSE';
        titleText='Ошибка оценки канала';
    else
        data=100*[p.deltaBer p.lowBer p.highBer];
        label='Снижение BER, процентные пункты';
        titleText='Ошибки при приёме QPSK';
    end
    errorbar(ax,cases.snrDb,data(:,1),data(:,1)-data(:,2),data(:,3)-data(:,1), ...
        'o','Color',[.02 .38 .44],'MarkerFaceColor',[.02 .38 .44],'LineWidth',1.6);
    yline(ax,0,'--','Color',[.7 .25 .09]);
    set(ax,'XTick',cases.snrDb,'XLim',[-1 25],'FontSize',11,'Box','off','YGrid','on');
    title(ax,titleText); xlabel(ax,'Es/N_0, дБ'); ylabel(ax,label);
end
title(layout,'Исходный каскад минус уточнённый. Положительные значения означают выигрыш','FontSize',14);
subtitle(layout,'200 парных кадров на точку, 95%-е интервалы','FontSize',11);
exportgraphics(f,fullfile(out,'gain.png'),'Resolution',120);
end
