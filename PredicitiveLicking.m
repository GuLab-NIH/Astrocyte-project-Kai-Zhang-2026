

% load folders
% load ('folders_allmice.mat')
rewardSeg={};
lickSeg={};
positionSeg={};
timeSeg={};
startTrack=50;% cm
stopTrack=900;% cm

for n=1:length(folders_allmice)
    disp(n)
    for i=1:length(folders_allmice{n})

        cd(folders_allmice{n}{i})
        files = dir('*.txt');
        all_files = vertcat(files.name);
        for  day = 1:length(files)

            [rewardSeg{n}{i}{day},lickSeg{n}{i}{day},positionSeg{n}{i}{day},timeSeg{n}{i}{day}] = allRBRVirmenData(all_files(day,:),startTrack,stopTrack);

        end
    end
end


%%
beforeDistance=10;% pre reward distance
afterDistance=60;% post reward distance
threshold = 0.6;% lick threshold
allLickEachDay=nan(length(lickSeg),length(lickSeg{2}),length(lickSeg{1}{1}));
allLickRBREachDay={};

for n=1:length(lickSeg)
    for i=1:length(lickSeg{n})
        [allLickEachDay(n,i,:),allLickRBREachDay(n,i,:)] = predLickingPercentileRollingWindowAvgRun_RBR(lickSeg{n}{i},rewardSeg{n}{i},positionSeg{n}{i},threshold,beforeDistance,afterDistance);
    end
end


pLickpercent_control=squeeze(allLickEachDay(1,:,:));
pLickpercent_inhibitor=squeeze(allLickEachDay(2,:,:));

% 1. across days
days=[1:7*size(pLickpercent_control,2)/8]';
% control
n=size(pLickpercent_control,1);
avg_pLickpercent1=nanmean(pLickpercent_control,1);
std_pLickpercent1=nanstd(pLickpercent_control,1);
sem_pLickpercent1=std_pLickpercent1/sqrt(n);
[r1,p1]=corr(avg_pLickpercent1(1+size(pLickpercent_control,2)/8:end)',days);


% inhibitor
n=size(pLickpercent_inhibitor,1);
avg_pLickpercent=nanmean(pLickpercent_inhibitor,1);
std_pLickpercent=nanstd(pLickpercent_inhibitor,1);
sem_pLickpercent=std_pLickpercent/sqrt(n);
[r2,p2]=corr(avg_pLickpercent(1+size(pLickpercent_inhibitor,2)/8:end)',days);

[p3,~,~,effectSize]=anovaRM2W_full_BH(allMice1,allMice);
p3=p3(1);
figure, 
errorbar(avg_pLickpercent1,sem_pLickpercent1,'-r');hold on
errorbar(avg_pLickpercent,sem_pLickpercent,'-g')

xlabel('Days')
ylabel('Predictive licking (%)')
legend('Control','Inhibitor')
title(['PLicking, p(anova)=',num2str(p3),', Control: p=',num2str(p1),', r= ',num2str(r1), '; Inhibition: p=',num2str(p2), ', r= ',num2str(r2)])

%% for astrocytic inhibition, day grouped
data1=pLickpercent_control(:);
data2=pLickpercent_inhibitor(:);

figure;

NN1=length(data1);
NN2=length(data2);
Origin1 = [repmat({'Astrocyte'}, NN1, 1); repmat({'Neuron'}, NN2, 1)];
MPG1=[data1;data2];

figure
vs = violinplotBB(MPG1, Origin1,[],'ShowData',false); % no individual spots
%vs = violinplotBB(MPG1, Origin1);
xlim([0.5, 2.5]);
ylabel('PL')
hL1 = lillietest(data1);
hL2 = lillietest(data2);
if hL1 == 1 || hL2 == 1
    [p, ~, stats] = ranksum(data1, data2);
    % effect size d
     U1 = stats.ranksum - NN1*(NN1 + 1)/2;
        rankBiserial = 2*U1/(NN1*NN2) - 1;
        title(['p(ranksum)=',num2str(p),'; d=',num2str(rankBiserial)])
else
    [~, p] = ttest2(data1, data2);
    % effect size d
    pooledSD = sqrt(((NN1-1)*var(data1) + (NN2-1)*var(data2)) / (NN1+NN2-2));
    d = (mean(data1) - mean(data2)) / pooledSD;
    title(['p(ttest2)=',num2str(p),'; d=',num2str(d)])
end
%saveas(gcf,'pLickpercent_PL10cmTrack50_900cmAllLaps_YiNewCode_allSessions_similiarSpeed_violin')

%% for neural inhibition
data1=pLickpercent(1,:)';
data2=pLickpercent(2,:)';

figure;

means = [nanmean(data1) nanmean(data2)];
sem1 = nanstd(data1) / sqrt(sum(~isnan(data1)));
sem2 = nanstd(data2) / sqrt(sum(~isnan(data2)));
sems = [sem1 sem2];

hold on
% Bar plot of means
bar([1 2], means, ...
    'FaceColor', [0.8 0.8 0.8]);% box color

errorbar([1 2], means, sems, ...
    'k', ...
    'LineStyle', 'none', ...
    'LineWidth', 1.2, ...
    'CapSize', 10);

for i = 1:length(data1)
    plot([1 2], [data1(i) data2(i)], '-k', 'LineWidth', 0.5); % line color
    plot(1, data1(i), 'k', 'MarkerFaceColor', 'r'); 
    plot(2, data2(i), 'k', 'MarkerFaceColor','g');
end
hold off
xlim([0.25 2.75])
xticks([1 2])

xticklabels({'saline','DCZ'})
ylabel('Time (s)')

diff=data1-data2;
[hL,pL] = lillietest(diff);
if hL == 1
    p = signrank(data1, data2);
    dnz = diff(diff ~= 0);% Exclude zero differences
    ranks = tiedrank(abs(dnz));
    Wplus  = sum(ranks(dnz > 0));
    Wminus = sum(ranks(dnz < 0));
    if isempty(dnz)
        rankBiserial = NaN;  % Undefined when all differences are zero
    else
        rankBiserial = (Wplus - Wminus) / (Wplus + Wminus);
    end
   
    title(['p(signrank)=',num2str(p),'; d=',num2str(rankBiserial)])
else
    [~, p] = ttest(data1, data2);
     d = mean(diff) / std(diff);
    title(['p(ttest)=',num2str(p),'; d=',num2str(d)])
end