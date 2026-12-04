%% This code is used for spearman's rank correaltion of spatial sequence

% load data
%load('mice_all_activity.mat')

spearManP=[];
spearManP_shuffle=[];
shuffles=1000;
for i=1:length(mice_all_activity)
    eachmouse=mice_all_activity{i};% including the two days (FT and day 1 in the NT, or day 1 and day 7 in the NT)
    data1=eachmouse{1};
    data2=eachmouse{2};
    [~,peaklocation1]=max(data1);
    [~,peaklocation2]=max(data2);
    

     % same order/ cross validate
      [~,order]=sort(peaklocation1);
      data1New=data1(:,order);
      data2New=data2(:,order);
      [~,peaklocation1]=max(data1New);
      [~,peaklocation2]=max(data2New);

      pp= corr(peaklocation1', peaklocation2', 'Type', 'Spearman');
      spearManP=[spearManP;pp];

     shuffle_pp=[];
    for m=1:shuffles

        data1_shuffle=data1(:,randperm(length(peaklocation1)));
        data2_shuffle=data2(:,randperm(length(peaklocation2)));
        [~,peaklocation11]=max(data1_shuffle);
        [~,peaklocation22]=max(data2_shuffle);
    
         % same order/ cross validate
         [~,order1]=sort(peaklocation11);
          data1_shuffleNew=data1_shuffle(:,order1);
          data2_shuffleNew=data2_shuffle(:,order1);
        [~,peaklocation11]=max(data1_shuffleNew);
        [~,peaklocation22]=max(data2_shuffleNew);

        spp = corr(peaklocation11', peaklocation22', 'Type', 'Spearman');
        shuffle_pp=[shuffle_pp;spp];
     end
        spearManP_shuffle=[spearManP_shuffle;nanmean(shuffle_pp)];

end
%%
group1=spearManP;
group2=spearManP_shuffle;

figure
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
xticklabels({'real','shuffle'})
%xticklabels({'astrocyte','neuron'})
ylabel('Spearman p')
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
   
    title(['p(signrank)=',num2str(p),'; d=',num2str(rankBiserial)])
else
    [~, p] = ttest(group1, group2);
     d = mean(diff) / std(diff);
    title(['p(ttest)=',num2str(p),'; d=',num2str(d)])
end
%saveas(gcf,'spearmanSpatial')
