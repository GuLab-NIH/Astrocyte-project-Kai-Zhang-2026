
% This code is used to plot spatial fields distribution

% load data from each imaging session to get spatial fields of each neurons

load('PValueClassifier_KY2_6_sig_speedOut\allCells.mat')
load('commonCells7days.mat')
f=allCells.dfofaveragesmoothFields(:,commonCells7days);
f1=zeros(size(f));
f1(f~=0)=1;%spatial field distribution 
%mice_all_com_field{o}{u}=f1; %combine all mice into this cell

%%
% load results of all mice generated from above 
% control
% load('mice_all_com_field1.mat')
h1=mice_all_com_field1;
day1=cell2mat(mice_all_com_field1{1});
day6=cell2mat(mice_all_com_field1{2});
day7=cell2mat(mice_all_com_field1{3});
before_7days1=day1;
after_7days1=(day6+day7)/2;
%  Diference between after and before 
change1=after_7days1-before_7days1;
% inhibition
% load('mice_all_com_field.mat')
h=mice_all_com_field;
day1=cell2mat(mice_all_com_field{1});
day6=cell2mat(mice_all_com_field{2});
day7=cell2mat(mice_all_com_field{3});
before_7days=day1;
after_7days=(day6+day7)/2;
change=after_7days-before_7days;


n=size(change1,2);
avg_yybefore_commonCells=nanmean(change1,2);
std_yybefore_commonCells=nanstd(change1,[],2);
sem_yybefore_commonCells=std_yybefore_commonCells/sqrt(n);


n1=size(change,2);
avg_yyafter_commonCells=nanmean(change,2);
std_yyafter_commonCells=nanstd(change,[],2);
sem_yyafter_commonCells=std_yyafter_commonCells/sqrt(n1);


% compare against zeros
ZZ1=zeros(size(change1,1));
[~,p1]=ttest2(change1',ZZ1');
locP1=find(p1<=0.05);

ZZ2=zeros(size(change,1));
[~,p2]=ttest2(change',ZZ2');
locP2=find(p2<=0.05);

% NT environment, track cue templates
tracklength=1000;
tempL=zeros(tracklength,1);
tempR=zeros(tracklength,1);

tempL(265:275)=1;
tempL(420:440)=1;
tempL(745:755)=1;
tempL(900:920)=1;

tempR(95:105)=1;
tempR(360:380)=1;
tempR(590:610)=1;
tempR(840:860)=1;

templateRL=tempR+tempL;
reward=500/5;
tempR=tempR(1:5:1000);
tempL=tempL(1:5:1000);
templateRL=tempR+tempL;

figure
stdshade(avg_yybefore_commonCells,sem_yybefore_commonCells,'r',0.3);hold on
stdshade(avg_yyafter_commonCells,sem_yyafter_commonCells,'g',0.3);hold on

yMin = min(ylim);
yMax = max(ylim);hold on

tempR_adj = tempR;
tempR_adj(tempR == 0) = yMin;
tempR_adj(tempR == 1) = yMax;
tempL_adj = tempL;
tempL_adj(tempL == 0) = yMin;
tempL_adj(tempL == 1) = yMax;

plot(tempR_adj,'k')
plot(tempL_adj,'k')

% compare against zeros
plot(locP1, avg_yybefore_commonCells(locP1) + sem_yybefore_commonCells(locP1), ...
    '.', 'Color', [145 42 137]/255, 'MarkerSize', 12);
hold on

plot(locP2, avg_yyafter_commonCells(locP2) + sem_yyafter_commonCells(locP2), ...
    '.', 'Color', [112 108 110]/255, 'MarkerSize', 12);
hold on

line([reward reward],[yMin yMax],'LineStyle','--')
xlabel('Track position (cm)')
ylabel('Spatial fields distribution (a.u)')
legend('Control','','Inhibitor')
title('learning change: Late-Early')
axis tight
