%this code is used to plot aligned lcomotion-induced calcium activity, speed, and pupil in some cases

% load data
% load('mice_all_alignedSpeed.mat')
% load('mice_all_alignedDfof.mat')
% load('mice_all_alignedPupil.mat')


mice_all_alignedSpeed1=[];
mice_all_alignedDfof1=[]; %1. reward stop vs. non-reward stop; 2.ctrl. vs. inh.; 3. control vs. NE depletion
%mice_all_alignedPupil=[];

for i=1:length(mice_all_alignedDfof_reward)
     mice_all_alignedSpeed1=[mice_all_alignedSpeed1;nanmean(mice_all_alignedSpeed{i},1)];
     mice_all_alignedDfof1=[mice_all_alignedDfof1;nanmean(mice_all_alignedDfof{i},1)];

     %mice_all_alignedPupil=[mice_all_alignedPupil;nanmean(mice_all_alignedPupil{i},1)];
end


fre=15;
fre=size(mice_all_alignedDfof1,2)/12;
QQ=[2*fre,7*fre,12*fre];
figure,
stdshade(nanmean(mice_all_alignedDfof1,1)',nansem(mice_all_alignedDfof1,1)','g', 0.3);hold on
stdshade(nanmean(mice_all_alignedSpeed1,1)',nansem(mice_all_alignedSpeed1,1)','k',0.3);hold on
%stdshade(nanmean(mice_all_alignedPupil,1)',nansem(mice_all_alignedPupil,1)','r', 0.3);hold on

% legend('Calcium activity','','Neuron','','Speed')
xticks([QQ])
xticklabels({'0','10','20'})
xlabel('Time (s)')
ymax=max(ylim);   
ymin=min(ylim);
% ylabel('DF/F (%)')
line([2*fre,2*fre],[ymin,ymax],'linestyle','--')
axis tight
%% statistics
% 1. reward stop vs. non-reward stop; 2.ctrl. vs. inh.; 3. control vs. NE depletion

mice_all_alignedDfof_reward1=mice_all_alignedDfof1; % 1. reward stop; 2.ctrl.; 3. control
mice_all_alignedDfof_nonreward1=mice_all_alignedDfof1;% do above steps again to get 1. non-reward stop; 2.inh.; 3. NE depletion

risetime_nonreward=[];
risetime_reward=[];

peakAmp_nonreward=[];
peakAmp_reward=[];


for ii=1:size(mice_all_alignedDfof_reward1,1)

     % 1. reward stop; 2.ctrl.; 3. control
    dd=mice_all_alignedDfof_reward1(ii,2*fre+1:end);
    ss=mice_all_alignedSpeed_reward1(ii,2*fre+1:end);

    [val,peakLoc]=max(dd); 
    peakAmp_reward=vertcat(peakAmp_reward,max(dd));
    dd=dd(1:peakLoc);
    val=val*0.5;
    [~,peakLoc]=min(abs(dd-val));
    risetime_reward=vertcat(risetime_reward,peakLoc/fre);
   % peakSpeed_reward=vertcat(peakSpeed_reward,max(ss));

 
    % 1. non-reward stop; 2.inh.; 3. NE depletion
    dd1=mice_all_alignedDfof_nonreward1(ii,2*fre+1:end);
    peakAmp_nonreward=vertcat(peakAmp_nonreward,max(dd1));

    [val1,peakLoc1]=max(dd1); 
    dd1=dd1(1:peakLoc1);
    val1=val1*0.5;
    [~,peakLoc1]=min(abs(dd1-val1));
    risetime_nonreward=vertcat(risetime_nonreward,peakLoc1/fre);
    % peakSpeed_nonreward=vertcat(peakSpeed_nonreward,max(ss1));

end

n = numel(risetime_reward);   % or size(data,1), depending on your data
pairID = strcat("P", string(1:n));
pairID = pairID(:);
figure;
subplot(121)
hold on
before = risetime_reward(:);
after  = risetime_nonreward(:);
x = [ones(size(before)), 2*ones(size(after))];
% plot([1 2], [before after]', '-o', 'LineWidth', 1.2)
for i = 1:length(pairID)
    plot([1 2], [before(i) after(i)], '-o', 'LineWidth', 1.2)
    
    % Label each pair near the right-side point
    text(2.03, after(i), pairID{i}, ...
        'VerticalAlignment', 'middle', ...
        'FontSize', 9)
end
hold off
xlim([0.75 2.25])
xticks([1 2])
xticklabels({'Reward','Non-reward'})
ylabel('Time (s)')

[hL1,pL] = lillietest(before);
[hL2,pL] = lillietest(after);
if hL1 == 1 || hL2 == 1
    p = signrank(before, after);
    title(['To half peak, p(signrank)=',num2str(p)])
else
    [~, p] = ttest(before, after);
    title(['To half peak, p(ttest)=',num2str(p)])
end



subplot(122)
hold on
before1 = peakAmp_reward(:);
after1  = peakAmp_nonreward(:);
% x = [ones(size(before)), 2*ones(size(after))];
% plot([1 2], [before after]', '-o', 'LineWidth', 1.2)
for i = 1:length(pairID)
    plot([1 2], [before1(i) after1(i)], '-o', 'LineWidth', 1.2)
    
    % Label each pair near the right-side point
    text(2.03, after1(i), pairID{i}, ...
        'VerticalAlignment', 'middle', ...
        'FontSize', 9)
end
hold off
xlim([0.75 2.25])
xticks([1 2])
xticklabels({'Reward stop','Non-reward stop'})
xticklabels({'Ctrl.','Inh.'})
xticklabels({'Control','Depletion'})
ylabel('DF/F')

[hL1,pL] = lillietest(before1);
[hL2,pL] = lillietest(after1);
if hL1 == 1 || hL2 == 1
    p = signrank(before1, before2);
    title(['Peak amplitude, p(signrank)=',num2str(p)])
else
    [~, p] = ttest(before1, before2);
    title(['Peak amplitude, p(ttest)=',num2str(p)])
end

