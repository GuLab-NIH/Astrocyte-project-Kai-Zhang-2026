%% plot instantaneous correlation between astrocyte activity and pupil/speed
% load data
% load('mice_all_corrPupil.mat')
% load('mice_all_corrSpeed.mat')

data1=mice_all_corrPupil;
data2=mice_all_corrSpeed;

% violin plot
figure
Origin1 = [repmat({'Pupil'}, length(data1), 1); repmat({'Speed'}, length(data2), 1)];
MPG1=[data1;data2];
vs = violinplotBB(MPG1, Origin1,[],'ShowData',false);% no individual spots
ylabel('Correlation');
xlim([0.5, 2.5]);

[hL1,pL] = lillietest(data1);
[hL2,pL] = lillietest(data2);
if hL1 == 1 || hL2 == 1
    p = ranksum(data1, data2);
    title(['p(ranksum)=',num2str(p)])
else
    [~, p] = ttest2(data1, data2);
    title(['p(ttest2)=',num2str(p)])
end

%% plot Performance of pupil diameter and speed using multi-timepoint expanded linear regression to predict astrocytic activity 
% load data
% load('mice_all_corrPupilRegression.mat')

nMice = numel(mice_all_corrPupilRegression);
Rall = nan(nMice, 6);
for i = 1:nMice
    result = mice_all_corrPupilRegression{i};

    Rall(i,1) = result.pupil.R_past;
    Rall(i,2) = result.speed.R_past;

    Rall(i,3) = result.pupil.R_future;
    Rall(i,4) = result.speed.R_future;

    Rall(i,5) = result.pupil.R_both;
    Rall(i,6) = result.speed.R_both;

end

R = nan(nMice, 3, 2);

R(:,1,1) = Rall(:,1);  % Past, Pupil
R(:,1,2) = Rall(:,2);  % Past, Speed

R(:,2,1) = Rall(:,3);  % Future, Pupil
R(:,2,2) = Rall(:,4);  % Future, Speed

R(:,3,1) = Rall(:,5);  % Both, Pupil
R(:,3,2) = Rall(:,6);  % Both, Speed


% pair-wise plot of multiTimeCorr between past and future in speed or pupil
group1=Rall(:,1); % pupil past
group2=Rall(:,3);% pupil future

group3=Rall(:,2); % speed past
group4=Rall(:,4);% speed future


figure;
subplot(121)
means = [nanmean(group1) nanmean(group2)];
sem1 = nanstd(group1) / sqrt(sum(~isnan(group1)));
sem2 = nanstd(group2) / sqrt(sum(~isnan(group2)));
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

for i = 1:length(group1)
    plot([1 2], [group1(i) group2(i)], '-k', 'LineWidth', 0.5); % line color
    plot(1, group1(i), 'k', 'MarkerFaceColor', 'r'); 
    plot(2, group2(i), 'k', 'MarkerFaceColor','g');
end

hold off
xlim([0.25 2.75])
xticks([1 2])
xticklabels({'Past','Future'})
ylabel('Correaltion')

[hL1,pL] = lillietest(group1);
[hL2,pL] = lillietest(group2);
if hL1 == 1 || hL2 == 1
    p = signrank(group1, group2);
    title(['Pupil, p(signrank)=',num2str(p)])
else
    [~, p] = ttest(group1, group2);
    title(['Pupil, p(ttest)=',num2str(p)])
end


subplot(122)
means = [nanmean(group3) nanmean(group4)];
sem1 = nanstd(group3) / sqrt(sum(~isnan(group4)));
sem2 = nanstd(group3) / sqrt(sum(~isnan(group4)));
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

for i = 1:length(group3)
    plot([1 2], [group3(i) group4(i)], '-k', 'LineWidth', 0.5); % line color
    plot(1, group3(i), 'k', 'MarkerFaceColor', 'r'); 
    plot(2, group4(i), 'k', 'MarkerFaceColor','g');
end

hold off
xlim([0.25 2.75])
xticks([1 2])
xticklabels({'Past','Future'})
ylabel('Correaltion')
[hL1,pL] = lillietest(group3);
[hL2,pL] = lillietest(group4);
if hL1 == 1 || hL2 == 1
    p = signrank(group3, group4);
    title(['Pupil, p(signrank)=',num2str(p)])
else
    [~, p] = ttest(group3, group4);
    title(['Pupil, p(ttest)=',num2str(p)])
end

% compaison between speed and pupil in past or future 
hL1 = lillietest(group1);
hL2 = lillietest(group3);

if hL1 == 1 || hL2 == 1
    pPast = ranksum(group1, group3);
    testPast = 'ranksum';
else
    [~, pPast] = ttest2(group1, group3);
    testPast = 'ttest2';
end

hL1 = lillietest(group2);
hL2 = lillietest(group4);

if hL1 == 1 || hL2 == 1
    pFuture = ranksum(group2, group4);
    testFuture = 'ranksum';
else
    [~, pFuture] = ttest2(group2, group4);
    testFuture = 'ttest2';
end

sgtitle({
    sprintf('Past, p(%s) = %.4g', testPast, pPast)
    sprintf('Future, p(%s) = %.4g', testFuture, pFuture)
});