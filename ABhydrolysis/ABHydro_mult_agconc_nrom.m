%Harris,Conor
clear all;close all;clc

files = {"hydrogel-types.xlsx","concentration-AG.xlsx"};
nn = 1;
mm =1;

legnames = {'PVA-AG';'AG 0.9';'GG';'AG 0.5';'AG 0.9 (AlCl_3)';'AG 1.6';'control'};
colors = {'#D81B60','#D81B60','#D81B60','#1E88E5','#1E88E5','#1E88E5',...
    '#FFC107','#FFC107','#FFC107','#004D40','#004D40','#004D40'};
colorsli = {'#D81B60','#1E88E5','#004D40','#1E88E5','#1E88E5','#1E88E5','#FFC107',};
colorsln = {'#D81B60','#1E88E5','#004D40','#FFC107','#1E88E5','#1E88E5','#1E88E5','#FFC107',};


for kk = 1:length(files)
data = readtable(files{kk});

%% Convert to output type
% verifydata = table2array(verifydata);

%% Clear temporary variables
clear opts



num_sam =4;
reps = 3;
names = [{[1:4]},{[4:8]}]
name2 = [names{kk}];
cats = categorical(name2)
% cats = reordercats(cats,name2);

d = data.time;
PA = [data.pva1,data.pva2,data.pva3,data.ag1,data.ag2,data.ag3,... 
    data.gg1,data.gg2,data.gg3,data.tbos1,data.tbos2,data.tbos3];

colors = {'#D81B60','#D81B60','#D81B60','#1E88E5','#1E88E5','#1E88E5',...
    '#FFC107','#FFC107','#FFC107','#004D40','#004D40','#004D40'};
symb = {'o','o','o','^','^','^',...
    'd','d','d','s','s','s'};

shapes = {'o','^','d','s'};
lines = {'--','--','--','--'};
% colorsli = {'#D81B60','#1E88E5','#004D40','#FFC107',};


conc = [];
rates = [];
c_mean = [];
c_std = [];
r_mean = [];
r_meant = [];
r_std = [];
r_stdt = [];

sz = size(PA);
for j = 1:sz(2);
for i = 1:length(d)

MWBut = 74.121; %ug/umol



mlb = 103-1.*(i-1);
mlb = mlb./1000;%L in bottle
mli = data.dilution(i)*10^(-6);%uL pulled from bottle
% mli = mlb;
mlf = 25*10^(-3)+mli; % uL in voa 
concf = mli./mlf; % concentration factor ml_initial / ml_final
df = 1./concf; %dilution factor volume %ml_final / ml_initial
% conc = PA.*RF; %ug/L
% mmoh = 128543;
% bmoh = -599920;
mmoh = 128231;
bmoh = -4222;
conc(i,j) = (PA(i,j)-bmoh)./(mmoh); %ug/L
% conc = conc./concf./1000;
% conc = conc;
%*mlb./MWBut*1000;
%.*mlb./MWBut;
conc(i,j) = conc(i,j)*df; % ug/L
conc(i,j)= conc(i,j)./(MWBut); % umol/L
conc(i,j) =mlb*conc(i,j); % umol
% conc = conc*10^(-6); %umol
end
end



c=1
sz = size(conc);
for i = 1:sz(2);
    rates(:,i) = polyfit(d,conc(:,i),1);
end



for i = 1:num_sam
    for m = 1:sz(1)
    c_mean(m,i) = mean(conc(m,c:(c+reps-1)));
    c_std(m,i) = std(conc(m,c:(c+reps-1)));
    end
    r_mean(:,i) = mean(rates(1,c:(c+reps-1)));
    r_std(:,i) = std(rates(1,c:(c+reps-1)));
    c = c+reps;
end

ratesfull{kk} = rates;

x = [0:0.1:100]
% for j = 1:num_sam
% dfit = [d(1);d(11:12)]
dfit = d;
% concfit(:,1) = [conc(1,1); conc(11:12,1)];
% 
% concfit(:,2) = [conc(1,4); conc(11:12,4)];
for jj = 1:num_sam

    fitresult = fit(dfit,c_mean(:,jj),'poly1')
f(1,jj) = fitresult.p1;
f(2,jj) = fitresult.p2;
ci = confint(fitresult,0.95);
cilower = ci(1,:);
ciupper = ci(2,:);

% % f(:,2) = polyfit(dfit,c_mean(:,2),1);
fit1(:,jj) = x*f(1,jj) + f(2,jj);
fitcil(jj,:) = x*cilower(1,1) + cilower(1,2);
fitciu(jj,:) = x*ciupper(1,2) + ciupper(1,2);


end
% fit1(:,2) = x*f(1,2) + f(2,2);
% end


leg = length(c_std);

ind = find(c_std < 0.0001);
c_std(ind) = NaN;

fontsz = 18;
figure(1)
hold on

for j = 1:num_sam
pk(j) = plot(d,c_mean(:,j),shapes{j},'LineWidth',7,'Color',colorsln{nn},'MarkerFaceColor','none');
err(j) = errorbar(d,c_mean(:,j),c_std(:,j),'LineWidth',1.5,'CapSize',16, 'LineStyle','none','Color',colorsln{nn},'Marker','none');
% pk(j) = scatter(d,c_mean(:,j),150,shapes{j},'MarkerEdgeColor', colorsli{j},'LineWidth',2);
% err(j).Color(4) = 0.75;
% pks(j) = scatter(d,c_mean(:,j),200,'Marker',shapes{j},'LineWidth',1.5,'CData',[0 0 0]);%'MarkerEdgeColor',pk(j).Color,'MarkerFaceColor',pk(j).Color,'MarkerEdgeAlpha',0.5,'MarkerFaceAlpha',0.2);%,'Marker','.','Size',30,'MarkerFaceColor','auto','MarkerFaceAlpha',0.2);
% cipl = patch([x(1) x(end) x(end) x(1)], [fitciu(j,1) fitciu(j,end) fitcil(j,end) fitcil(j,1)],'k');
% cipl.FaceColor = colorsli{j};
% cipl.FaceAlpha = 0.5;
% cipl.LineStyle = 'none';
pkl(j) = plot(x,fit1(:,j),lines{j},'LineWidth',3,'Color',colorsln{nn});
% cil(j) = plot(x,fitcil(j,:))
% ciu(j) = plot(x,fitciu(j,:))

% pkl(j).Color(4) = 0.5;
% 
nn = nn+1;
end

% 
% for i = 1:sz(2);
% pk(i) = plot(d,conc(:,i),symb{i},'MarkerSize',10,'Color',colors{i},'MarkerFaceColor','none','LineWidth',1.5);
% 
% end

[ lgd(i), objh ] = legend([pk(1:num_sam)],legnames,'Location','NorthWest','FontSize',fontsz);
objhl = findobj( objh, 'type', 'patch' ); %// objects of legend of type line
set( objhl, 'Markersize',11 ); %// set marker size as desired
set( objhl, 'LineWidth',2 ); %// set marker size as desired
% text(10,0.04,['k_{TBOS,1} =' num2str(f(1,1)) '[umol d^{-1}]'])

extd = [15 0];
amt = [10 20];

% ratetext = text(1,70,['\boldmath$\mathsf{k_{1-BuOH} =' num2str(f(1,1),'%.1f') '\: [\frac{\mu mol \: 1-BuOH}{d^{-1}}]}$'],'Interpreter','latex')
% ratetext.FontSize = 16;
% ratetext = text(20,(10*f(1,1) + f(2,1)-7.5),['\boldmath$\mathsf{k_{ctrl} =' num2str(f(1,2),'%.1f') '\: [\mu mol \: d^{-1}]}$'],'Interpreter','latex')
% ratetext.FontSize = 14;



% ktri1 = plot([10 20], [(amt(1)*f(1,1) + f(2,1)+extd(1)) (amt(2)*f(1,1) + f(2,1)+extd(1))],'k-')
% ktri2 = plot([10 20], [(amt(2)*f(1,1) + f(2,1)+extd(1)) (amt(2)*f(1,1) + f(2,1)+extd(1))],'k-')
% % ktri2 = plot([20 20], [(10*f(1,1) + f(2,1)+extd) (10*f(1,1) + f(2,1)+extd)],'k-')
% ktri2 = plot([10 10], [(amt(1)*f(1,1) + f(2,1)+extd(1)) (amt(2)*f(1,1) + f(2,1)+extd(1))],'k-')
% 
% 
% ktri1 = plot([20 30], [(amt(2)*f(1,2) + f(2,2)-extd(2)) (amt(2)*f(1,2) + f(2,2)-extd(2))],'b-')
% ktri2 = plot([20 30], [(amt(2)*f(1,2) + f(2,2)-extd(2)) (2*amt(1)*f(1,2) + f(2,2)-extd(2))],'b-')
% % ktri2 = plot([20 20], [(10*f(1,1) + f(2,1)+extd) (10*f(1,1) + f(2,1)+extd)],'k-')
% ktri2 = plot([30 30], [(amt(2)*f(1,2) + f(2,2)-extd(2)) (2*amt(1)*f(1,2) + f(2,2)-extd(2))],'b-')



ax = gca;
ax.XLim = [0 20];
ax.YLim = [0 20];
ylab = ylabel({'\boldmath$\mathsf{1-BuOH \: [ \mu mol]}$'});
ylab.Interpreter = 'latex'
ylab.FontSize = fontsz;
ylab.FontWeight = 'bold'
xlab = xlabel({'\boldmath$\mathsf{t\: [d]}$'});
xlab.Interpreter = 'latex'
xlab.FontWeight = 'bold'
xlab.FontSize = fontsz;
ax.LineWidth = 3;
ax.FontSize = 18;
ax.FontWeight = 'bold';
box on
print('finalAB','-dtiff','-r600')

hold off

for i = 1:length(r_mean)
r_meant(i) = r_mean(i)./r_mean(end);
r_stdt(i) = r_meant(i).*sqrt((r_std(i)./r_mean(i)).^2 + (r_std(end)./r_mean(end)).^2);
end

tbosmean(kk) = r_meant(end);
tbosstd(kk) = r_stdt(end);

figure(2)
hold on
% b = bar(cats,r_mean);
% err = errorbar(cats,r_mean,r_std,'LineStyle','none','linewidth',2,'Color','k')

plxb = 1:num_sam-1;

for tt = plxb;
b(tt) = bar(cats(tt),r_meant(tt));
error(tt) = errorbar(cats(tt),r_meant(tt),r_stdt(tt));
b(tt).FaceColor = colorsli{mm};
b(tt).EdgeColor = colorsli{mm};
b(tt).FaceAlpha = 0.4;

b(tt).LineWidth = 2;

error(tt).LineWidth = 2;
error(tt).CapSize = 25;
error(tt).Color = [0 0 0];
error(tt).LineStyle = 'none';
mm = mm+1;
end
hold off
end
% b(1).FaceColor = '#999999'; %'#a6a6a6'
% % b(1).EdgeColor = '#999999';
% b(1).FaceAlpha = 0.4;
% b.LineWidth = 3;
figure(2)
hold on
tbosm = mean(tbosmean);
tbostd = tbosm.*sqrt((tbosstd(1)./tbosmean(1)).^2 + (tbosstd(2)./tbosmean(2)).^2);

b(mm) = bar(categorical(mm),tbosm);
error(mm) = errorbar(categorical(mm),tbosm,tbostd);
b(mm).FaceColor = colorsli{mm};
b(mm).EdgeColor = colorsli{mm};
b(mm).FaceAlpha = 0.4;
b(mm).LineWidth = 2;

error(mm).LineWidth = 2;
error(mm).CapSize = 25;
error(mm).Color = [0 0 0];
error(mm).LineStyle = 'none';

ylab = ylabel({'';'\boldmath$\mathsf{\tilde{k}_{1-BuOH}}$'});
ylab.Interpreter = 'latex';
ylab.FontSize = 22;
xlab = xlabel({'\boldmath$\mathsf{TBOS \: immobilized \: / \: suspended}$'});
xlab.Interpreter = 'latex'
xlab.FontSize = 22;
% 
% high = 1.15;
% low = 1.1;
% asth = 1.25;
% 
% plot([1,1],[(max(r_mean(:,1))*low) (max(r_mean(:,2))*high)],'k-') 
% plot([1,2],[(max(r_mean(:,2))*high) (max(r_mean(:,2))*high)],'k-')
% plot([2,2],[(max(r_mean(:,2))*high) (max(r_mean(:,2))*low)],'k-')
% text(mean([1 2]), (max(r_mean(:,2))*asth), '\ast','FontSize',24)
% 
ax = gca;
ax.YLim = [0 2];
xlim([categorical(1) categorical(7)])
% ytickformat('%.1f')
ax.LineWidth = 3;
ax.FontSize = 18;
% ax.FontWeight = 'bold';
xticklabels(legnames)
% ax.TickLabelInterpreter = 'latex';
% % b.FaceAlpha = 0.60;
% % b(2).FaceColor = '#a6a6a6'; 
box on
hold off

 ratescomb = [ratesfull{1} ratesfull{2}]
 test = mean(mean([ratescomb(1,10:12); ratescomb(1,22:24)]))
 ratescomb = ratescomb/test

 ratescomb = rot90(ratescomb(1,:),3);
 ratesg = {'PVA-AG','PVA-AG','PVA-AG','AG 0.9','AG 0.9','AG 0.9',...
     'LAGG','LAGG','LAGG','control','control','control','AG 0.5','AG 0.5','AG 0.5',...
     'AG 0.9 Al^{3+}','AG 0.9 Al^{3+}','AG 0.9 Al^{3+}','AG 1.6','AG 1.6','AG 1.6',...
     'control','control','control'};
 ratesg = categorical(ratesg);
 ratesg = reordercats(ratesg,{'control','PVA-AG','LAGG','AG 0.5','AG 0.9','AG 0.9 Al^{3+}','AG 1.6'});
  ratescombplot = ratescomb;
ratescomb = reshape(ratescomb,reps,[]);
ratescombnew = [ratescomb(:,4) ratescomb(:,8) ratescomb(:,1) ratescomb(:,3) ratescomb(:,5) ratescomb(:,2) ratescomb(:,6:7)];
colorg = {'#D81B60','#D81B60','#D81B60',...
    '#1E88E5','#1E88E5','#1E88E5',...
    '#004D40','#004D40','#004D40',...
    '#FFC107','#FFC107','#FFC107',...
    '#1E88E5','#1E88E5','#1E88E5',...
    '#1E88E5','#1E88E5','#1E88E5',...
    '#1E88E5','#1E88E5','#1E88E5',...
    '#FFC107','#FFC107','#FFC107'};
colorg = {'#FFC107','#D81B60','#004D40','#1E88E5','#1E88E5','#1E88E5','#1E88E5'};


figure(3)
hold on
uniqrates = unique(ratesg);
for jj = 1:length(uniqrates)
    indx = find(ratesg == uniqrates(jj));
bbplot(jj) = boxchart(ratesg(indx),ratescombplot(indx));
testplot1(jj) = scatter(jj*ones(length(rates(indx)),1),ratescombplot(indx),'MarkerEdgeColor',colorg{jj});
testplot2(jj) = scatter(jj,mean(ratescombplot(indx)),50,'MarkerEdgeColor',colorg{jj},'Marker','x');
testplot1(jj).LineWidth = 1.5;
testplot2(jj).LineWidth = 1.5;
bbplot(jj).BoxFaceColor = colorg{jj};
bbplot(jj).LineWidth = 1.5;
bbplot(jj).BoxWidth = 0.75;
end
ax = gca;
ax.LineWidth = 3;
ax.YLim = [0.5 2];
ax.FontSize = 16;
% ylab = ylabel({'';'\boldmath$\mathsf{k_{1-BuOH} \: [ \mu mol\:  d^{-1}]}$'});
ylab = ylabel({'';'\boldmath$\mathsf{\widetilde{k}_{1-BuOH}}$'});
ylab.Interpreter = 'latex';
ylab.FontSize = 22;
% xlab = xlabel({'\boldmath$\mathsf{TBOS \: immobilized \: / \: suspended}$'});
% xlab.Interpreter = 'latex'
% xlab.FontSize = 22;
% 
box on
hold off


[~,TB,stats] = anova1(ratescombnew,{'TBOS', 'TBOS', 'PVA', 'GG', 'AG 0.5' 'AG 0.89' 'AG AlCl' 'AG 1.57'});



