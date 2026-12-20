function plot_paired_study(out)
%PLOT_PAIRED_STUDY Разность средних по парным реализациям и 95%-е интервалы.
t=readtable(fullfile(out,'comparison.csv'));
t=t(t.methodId==2 & t.model==0 & t.tauFactor==1 & t.fdFactor==1,:);
fields={'snrDb','pilots','radius','fd','tau'};
labels={'Es/N_0, дБ','Число пилотов','Радиус окна, символы','Нормированный доплер','Задержка, отсчёты'};
fig=figure('Visible','off','Color','white','Position',[10 10 1260 720]);
cleanup=onCleanup(@() close(fig));
tiles=tiledlayout(fig,2,3,'TileSpacing','compact','Padding','compact');
for j=1:6
    ax=nexttile(tiles);
    if j<=5
        a=t{:,fields}; other=setdiff(1:5,j);
        sub=sortrows(t(all(a(:,other)==a(1,other),2),:),fields{j});
        xlabels=string(sub.(fields{j}));
        lab=labels{j};
    else
        sub=readtable(fullfile(out,'comparison.csv'));
        sub=sub(sub.methodId==2 & sub.model==2,:);
        xlabels=string(sub.fd);
        lab='Нормированный доплер при ICI';
    end
    x=1:height(sub);
    errorbar(ax,x,sub.delta,sub.delta-sub.low,sub.high-sub.delta,'o', ...
        'Color',[.02 .38 .44],'MarkerFaceColor',[.02 .38 .44],'LineWidth',1.7);
    yline(ax,0,'--','Color',[.68 .25 .09],'LineWidth',1.1);
    set(ax,'XTick',x,'XTickLabel',xlabels,'XLim',[.5 numel(x)+.5], ...
        'FontSize',11,'Box','off','YGrid','on');
    xlabel(ax,lab); ylabel(ax,'Разность NMSE');
end
title(tiles,'Каскад минус 2D-Wiener. Выше нуля ошибка каскада больше','FontSize',16);
subtitle(tiles,'200 парных реализаций на точку, 95%-е интервалы. Масштаб по вертикали различается.','FontSize',12);
exportgraphics(fig,fullfile(out,'delta.png'),'Resolution',120);
end
