
% This code is used plot decding performance between astrocytes and neurons

allMice1=zeros(length(mice_all_perCorrected1),8);
allMice=zeros(length(mice_all_perCorrected),8);

for i=1:length(mice_all_perCorrected)
    allMice1(i,:)=cell2mat(mice_all_perCorrected1{i});
    allMice(i,:)=cell2mat(mice_all_perCorrected{i});

end

days=[1:size(allMice,2)-1]';
[~,p2]=corr(nanmean(allMice(:,2:end))',days);


[~,p1]=corr(nanmean(allMice1(:,2:end))',days);

p3=anovaRM2W_full_BH(allMice(:,1:end),allMice1(:,1:end));
p3=p3(1);

figure,hold on
errorbar((0:size(allMice1,2)-1),nanmean(allMice1,1),nansem(allMice1,1),'-r')
errorbar((0:size(allMice,2)-1),nanmean(allMice,1),nansem(allMice,1),'-g')
xlabel('Days')
ylabel('Percentage corrected (%)')
title(['Learning, p(anova)=',num2str(p3),', Astrocyte: p=',num2str(p1),', r= ',num2str(r1), '; Neuron: p=',num2str(p2), ', r= ',num2str(r2)])
legend('Astrocyte', 'Neuron')
