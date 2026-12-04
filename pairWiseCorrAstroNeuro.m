
 % method to get pairwise correlation for each session
 % load data from each imaging session
name='dfof_sig*';
F=dir(name);
load(F(1).name); 
C = corr(dfof_sig);             
upperVals = C(triu(true(size(C)),1)); % pairwise correlation

%%

% plot
 % load results of pairwise correlation from all imaging sessions
% load('mice_sync_mean1.mat')% astrocytes, 8 sessions (FT and 7 days of NT) of each mouse

nMice = numel(mice_sync_mean1);       
nFields = numel(mice_sync_mean1{1});  
combined = cell(1, nFields);
for f = 1:nFields
    % Collect all data for subcell f across mice
    temp = cellfun(@(x) x{f}(:), mice_sync_mean1, 'UniformOutput', false);
    
    % Concatenate vertically
    combined{f} = vertcat(temp{:});
end
maxlen = max(cellfun(@numel, combined));
allMice1 = NaN(maxlen, nFields);
for f = 1:nFields
    data = combined{f};
    allMice1(1:numel(data), f) = data;
end

% load('mice_sync_mean.mat')% neurons, 8 sessions (FT and 7 days of NT) of each mouse

nMice = numel(mice_sync_mean);       
nFields = numel(mice_sync_mean{1});  
combined = cell(1, nFields);
for f = 1:nFields
    % Collect all data for subcell f across mice
    temp = cellfun(@(x) x{f}(:), mice_sync_mean, 'UniformOutput', false);
    
    % Concatenate vertically
    combined{f} = vertcat(temp{:});
end
maxlen = max(cellfun(@numel, combined));
allMice = NaN(maxlen, nFields);
for f = 1:nFields
    data = combined{f};
    allMice(1:numel(data), f) = data;
end

[p3,~,~,effectSize]=anovaRM2W_full_BH(allMice1,allMice);
p3=p3(1);


figure,hold on
errorbar([0:7],nanmean(allMice1,1),nansem(allMice1,1))
errorbar([0:7],nanmean(allMice,1),nansem(allMice,1))
xlabel('Days')
ylabel('Correlation')
legend('Astrocytes','Neurons')
title(['p(anova)=',num2str(p3)])
