
% This code is used to get spatial selectivity and coverage

% load data from each imaging session to get spatial selectivity and
% coverage, and RBR correlation

name='dfofaveragesmooth_sig*';% spatially binned activity
F=dir(name);
for n=1:size(F,1)
    load(F(n).name);
end

load('PValueClassifier_KY2_6_sig_speedOut/allCells.mat')

load('commonCells7days.mat')
allCells.inFieldBins=allCells.inFieldBins(commonCells7days);% spatial fields

% 1.coverage of spatial fields on the track (%)
 fieldPer=[];
for nCell=1:length(allCells.inFieldBins)
     AAA=length(allCells.inFieldBins{nCell})/size(dfofaveragesmooth_sig,1);
     fieldPer=[fieldPer,AAA*100];
end


% 2.spatial selectivity: % (transients within fields - transients noninfields)/(transients within fields + transients noninfields)
dfofaveragesmooth_sig=allCells.dfofaveragesmooth(commonCells7days);
dfofaveragesmooth_sig=normalize(dfofaveragesmooth_sig,1,'range');
non_nan_indices= [];
for k=1:length(allCells.inFieldBins)
    if ~isnan(allCells.inFieldBins{k})
        non_nan_indices=[non_nan_indices,k];
    end
end

 dfof_ratio=nan(length(commonCells7days),1)';% just common cells

for kk=1:length(non_nan_indices)
    f=dfofaveragesmooth_sig(:,non_nan_indices(kk));
    dfof_infield=f(allCells.inFieldBins{non_nan_indices(kk)});
    nonFieldIdx=setdiff([1:length(f)],allCells.inFieldBins{non_nan_indices(kk)});
    dfof_noninfield=f(nonFieldIdx);
    ratio=(nanmean(dfof_infield)-nanmean(dfof_noninfield))/(nanmean(dfof_infield)+nanmean(dfof_noninfield));
    dfof_ratio(non_nan_indices(kk))=ratio;
end


%3.RBR correlation
load('RunByRun_sig\corrInfoSpeedOut.mat','corrInfo')
RBRCorr=corrInfo.meantoOthers;


%%
% mice_all_InfieldRatio{i}{j}=dfof_ratio;
% mice_all_fieldPer{i}{j}=fieldPer;
%mice_all_com_corr{i}{j}=corrInfo.meantoOthers;

% load results of all mice generated above 
% control
% load('mice_all_fieldPer1.mat')
% load('mice_all_InfieldRatio1.mat')
% load('mice_all_com_corr1.mat')

% inhibition
% load('mice_all_fieldPer.mat')
% load('mice_all_InfieldRatio.mat')
% load('mice_all_com_corr.mat')

%%
% combine all cells on each day together
% control
C=mice_all_fieldPer1; % or mice_all_InfieldRatio1, mice_all_com_corr1
out = cell(1, length(C{1}));
for j = 1:length(out)
    out{j} = vertcat(C{1}{j}, C{2}{j}, C{3}{j});
end
combined1= horzcat(out{:});% 1st row is day 1, 2nd row is day 6, 3rd row is day7, each column is one cell


% inhibition
C=mice_all_fieldPer; % or mice_all_InfieldRatio, mice_all_com_corr
out = cell(1, length(C{1}));
for j = 1:length(out)
    out{j} = vertcat(C{1}{j}, C{2}{j}, C{3}{j});
end
combined= horzcat(out{:});% 1st row is day 1, 2nd row is day 6, 3rd row is day7, each column is one cell

%1.  plot difference: early - late learning
before1=combined1(1,:);
after1=(combined1(2,:)+combined1(3,:))/2;
data1=after1-before1;
before=combined(1,:);
after=(combined(2,:)+combined(3,:))/2;
data2=after-before;

NN1=length(data1);
NN2=length(data2);
Origin1 = [repmat({'Control'}, NN1, 1); repmat({'inhibitor'}, NN2, 1)];

MPG1=[data1';data2'];
figure
vs = violinplotBB(MPG1, Origin1,[],'ShowData',false);% no individual spots
xlim([0.5, 2.5]);
ylabel('Difference')

[hL1,pL] = lillietest(data1);
[hL2,pL] = lillietest(data2);
if hL1 == 1 || hL2 == 1
    p = ranksum(data1, data2);
    title(['After - before: con (',num2str(length(data1)), ' cells) VS inhi (',num2str(length(data2)), ' cells), p(ranksum)=',num2str(p)])
else
    [~, p] = ttest2(data1, data2);
    title(['After - before: con (',num2str(length(data1)), ' cells) VS inhi (',num2str(length(data2)), ' cells), p(ttest2)=',num2str(p)])
end

%2. plot early and late learning separately
before1=combined1(1,:);
after1=(combined1(2,:)+combined1(3,:))/2;
[~,p1]=ttest(before1,after1);

before=combined(1,:);
after=(combined(2,:)+combined(3,:))/2;
[~,p2]=ttest(before,after);
data = {before1, after1,before, after};
colors = [0.20 0.45 0.80;
          0.85 0.35 0.20];

[~,p3]=ttest2(before1,before);
[~,p4]=ttest2(after1,after);


pairs = cell(1,2);
means = NaN(1,length(out));
sems  = NaN(1,length(out));

for g = 1:2
    idx = (g-1)*2 + [1 2];

    a = data{idx(1)}(:);
    b = data{idx(2)}(:);

    assert(numel(a) == numel(b), ...
        'Paired vectors must have the same length.');

    % Remove incomplete pairs
    valid = ~isnan(a) & ~isnan(b);
    pairs{g} = [a(valid), b(valid)];

    n = size(pairs{g},1);
    if n > 0
        means(idx) = mean(pairs{g},1);
    end
    if n > 1
        sems(idx) = std(pairs{g},0,1)/sqrt(n);
    end
end

figure;
hold on;

% Set each bar's color independently
barColors = [0.20 0.45 0.80;
             0.40 0.70 0.95;
             0.85 0.35 0.20;
             0.95 0.65 0.40];

% Separate opaque bar objects
for k = 1:length(out)
    bar(k, means(k), 0.6, ...
        'FaceColor', barColors(k,:), ...
        'EdgeColor', 'none', ...
        'FaceAlpha', 1);
end

% Paired observations
for g = 1:2
    idx = (g-1)*2 + [1 2];

    plot(idx, pairs{g}.', '-', ...
        'Color', colors(g,:), ...
        'MarkerFaceColor', colors(g,:), ...
        'MarkerSize', 4, 'LineWidth', 0.8);
end

% Mean ± SEM
errorbar(1:length(out), means, sems, '-', ...
    'MarkerFaceColor', 'k', ...
    'LineStyle', 'none', ...
    'LineWidth', 1.5, 'CapSize', 10);

xticks(1:length(out));
xticklabels({'Control before','Control after','Inhibition before','Inhibition after'});
xlim([0.5 4.5]);
ylabel('Spatial coverage (%)')
% ylabel('spatialSelectivity')
% ylabel('RBR correlation')
title(sprintf('p control = %.3g; p inhibition = %.3g; p before = %.3g; p after = %.3g', p1, p2,p3,p4));
box off;
hold off;

