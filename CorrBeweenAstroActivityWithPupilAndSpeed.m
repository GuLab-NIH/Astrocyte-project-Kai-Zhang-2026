
% plot instantaneous correlation between astrocyte activity and pupil/speed
% load data
% load('mice_all_corrPupil.mat')
% load('mice_all_corrSpeed.mat')

group1=mice_all_corrPupil;
group2=mice_all_corrSpeed;

figure;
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
xticklabels({'Pupil','Speed'})
ylabel('Correaltion')


diff=group1-group2;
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
% saveas(gcf,'alignedDfofNOInterP_VR_instantaneousCorrNEW_Yi')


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
%saveas(gcf,'alignedDfofNOInterP_VR_Enforced_multiTimeCorrNEW_Yi')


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

diff=group1-group2;
[hL,pL] = lillietest(diff);
if hL == 1
    p = signrank(group1, group2);
    dnz = diff(diff ~= 0);% Exclude zero differences
    ranks = tiedrank(abs(dnz));
    Wplus  = sum(ranks(dnz > 0));
    Wminus = sum(ranks(dnz < 0));
    if isempty(dnz)
        rankBiserial = NaN;  % Undefined when all differences are zero
    else
        rankBiserial = (Wplus - Wminus) / (Wplus + Wminus);
    end
   
    title(['pupil, p(signrank)=',num2str(p),'; d=',num2str(rankBiserial)])
else
    [~, p] = ttest(group1, group2);
     d = mean(diff) / std(diff);
    title(['pupil, p(ttest)=',num2str(p),'; d=',num2str(d)])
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
diff=group3-group4;
[hL,pL] = lillietest(diff);
if hL == 1
    p = signrank(group3, group4);
    dnz = diff(diff ~= 0);% Exclude zero differences
    ranks = tiedrank(abs(dnz));
    Wplus  = sum(ranks(dnz > 0));
    Wminus = sum(ranks(dnz < 0));
    if isempty(dnz)
        rankBiserial = NaN;  % Undefined when all differences are zero
    else
        rankBiserial = (Wplus - Wminus) / (Wplus + Wminus);
    end
   
    title(['speed, p(signrank)=',num2str(p),'; d=',num2str(rankBiserial)])
else
    [~, p] = ttest(group3, group4);
     d = mean(diff) / std(diff);
    title(['speed, p(ttest)=',num2str(p),'; d=',num2str(d)])
end

% comparison between speed and pupil in past or future 
diff=group1-group3;
[hL,pL] = lillietest(diff);
if hL == 1
    p = signrank(group1, group3);
    dnz = diff(diff ~= 0);% Exclude zero differences
    ranks = tiedrank(abs(dnz));
    Wplus  = sum(ranks(dnz > 0));
    Wminus = sum(ranks(dnz < 0));
    if isempty(dnz)
        rankBiserial = NaN;  % Undefined when all differences are zero
    else
        rankBiserial = (Wplus - Wminus) / (Wplus + Wminus);
    end
    pastTitle = sprintf( ...
    'Past, p(signrank) = %.4g; d = %.3f', ...
    p, rankBiserial);
   
else
    [~, p] = ttest(group1, group3);
     d = mean(diff) / std(diff);
    pastTitle = sprintf( ...
      'Past, p(ttest) = %.4g; d = %.3f', p, d);
end

diff=group2-group4;
[hL,pL] = lillietest(diff);
if hL == 1
    p = signrank(group2, group4);
    dnz = diff(diff ~= 0);% Exclude zero differences
    ranks = tiedrank(abs(dnz));
    Wplus  = sum(ranks(dnz > 0));
    Wminus = sum(ranks(dnz < 0));
    if isempty(dnz)
        rankBiserial = NaN;  % Undefined when all differences are zero
    else
        rankBiserial = (Wplus - Wminus) / (Wplus + Wminus);
    end
    futureTitle = sprintf( ...
        'Future, p(signrank) = %.4g; d = %.3f', ...
        p, rankBiserial);
else
    [~, p] = ttest(group2, group4);
     d = mean(diff) / std(diff);
     futureTitle = sprintf( ...
        'Future, p(ttest) = %.4g; d = %.3f', p, d);
end

sgtitle({pastTitle; futureTitle});
%saveas(gcf,'alignedDfofNOInterP_VR_multiTimeCorrNEW_YiSeparate')