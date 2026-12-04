%this code is used to plot aligned lcomotion-induced calcium activity, speed, and pupil in some cases

% load data
% load('mice_all_alignedSpeed.mat')
% load('mice_all_alignedDfof.mat')
% load('mice_all_alignedPupil.mat')


mice_all_alignedSpeed1=[];
mice_all_alignedDfof1=[]; %1. reward stop vs. non-reward stop; 2.ctrl. vs. inh.; 3. control vs. NE depletion
%mice_all_alignedPupil=[];

for i=1:length(mice_all_alignedDfof)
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

mice_all_alignedDfof_reward1=mice_all_alignedDfof11; % 1. reward stop; 2.ctrl.; 3. control
mice_all_alignedDfof_nonreward1=mice_all_alignedDfof1;% do above steps again to get 1. non-reward stop; 2.inh.; 3. NE depletion

risetime_nonreward=[];
risetime_reward=[];

peakAmp_nonreward=[];
peakAmp_reward=[];


for ii=1:size(mice_all_alignedDfof_reward1,1)

     % 1. reward stop; 2.ctrl.; 3. control; 4. astrocyte
    dd=mice_all_alignedDfof_reward1(ii,2*fre+1:12*fre);
   % ss=mice_all_alignedSpeed_reward1(ii,2*fre+1:end);

    [val,peakLoc]=max(dd); 
    peakAmp_reward=vertcat(peakAmp_reward,max(dd));
    dd=dd(1:peakLoc);
    val=val*0.5;
    [~,peakLoc]=min(abs(dd-val));
    risetime_reward=vertcat(risetime_reward,peakLoc/fre);
   % peakSpeed_reward=vertcat(peakSpeed_reward,max(ss));

 
    % 1. non-reward stop; 2.inh.; 3. NE depletion; 4. neuron
    dd1=mice_all_alignedDfof_nonreward1(ii,2*fre+1:12*fre);
    peakAmp_nonreward=vertcat(peakAmp_nonreward,max(dd1));

    [val1,peakLoc1]=max(dd1); 
    dd1=dd1(1:peakLoc1);
    val1=val1*0.5;
    [~,peakLoc1]=min(abs(dd1-val1));
    risetime_nonreward=vertcat(risetime_nonreward,peakLoc1/fre);
    % peakSpeed_nonreward=vertcat(peakSpeed_nonreward,max(ss1));

end
figure;
subplot(121)

data1 = risetime_reward(:);
data2  = risetime_nonreward(:);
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
% xticklabels({'Reward','Non-reward'})
% xticklabels({'astrocyte','neuron'})
% xticklabels({'control','inhibition'})
% xticklabels({'control','NE depletion'})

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
   
    title(['To half peak, p(signrank)=',num2str(p),'; d=',num2str(rankBiserial)])
else
    [~, p] = ttest(data1, data2);
     d = mean(diff) / std(diff);
    title(['To half peak, p(ttest)=',num2str(p),'; d=',num2str(d)])
end


subplot(122)
data1 = peakAmp_reward(:);
data2 = peakAmp_nonreward(:);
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


xlim([0.25 2.75])
xticks([1 2])
% xticklabels({'Reward','Non-reward'})
% xticklabels({'astrocyte','neuron'})
% xticklabels({'control','inhibition'})
% xticklabels({'control','NE depletion'})
ylabel('DF/F')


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
   
    title(['Peak amplitude, p(signrank)=',num2str(p),'; d=',num2str(rankBiserial)])
else
    [~, p] = ttest(data1, data2);
     d = mean(diff) / std(diff);
    title(['Peak amplitude, p(ttest)=',num2str(p),'; d=',num2str(d)])
end
