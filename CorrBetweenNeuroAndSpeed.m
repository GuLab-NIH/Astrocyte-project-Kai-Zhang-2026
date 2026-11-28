
% This code is used to calculate correlation between speed and dfof_sig using the same criteria as Moser's method

% load data from each imaging session to generate neuronal population activity and speed

load('abfFake.mat');
m='dfof_sig*';
d=dir(m);
for n=1:length(d)
   load(d(n).name);
end

t=abfFake.t(1:size(dfof_sig,1));
y=abfFake.y(1:size(dfof_sig,1));
% in recent moser's speed cell paper
%(https://www.cell.com/cell-reports/pdf/S2211-1247(20)31112-8.pdf) Y was smoothed by 0.8s gaussian filter. 
%since mean(diff(abfFake.t))=100s:
interval=mean(diff(abfFake.t));
nframeSmoothY=round(0.8/interval);
gaussianWindowY=gausswin(nframeSmoothY,1);
ysmooth=gaussianSmoothWithNan(y,gaussianWindowY);

speed=[0;diff(ysmooth)./diff(t)];

i1=speed<0;%get rid of transportation points
i2=speed>100;%get rid of too high speed, artifact due to smoothing
speed(i1)=nan;
speed(i2)=nan;

% in moser's speed cell paper
%(https://www.pnas.org/content/115/7/E1627/tab-figures-data) speed was smoothed by 0.8s gaussian filter. 
%but in this paper: (https://www.cell.com/cell-reports/pdf/S2211-1247(20)31112-8.pdf)
%there is no additional smoothing. So just followed the recent paper (Same
%paper as above), no smoothing
          
i=find(~isnan(speed));
useSpeed=speed(i);

%smooth it: in moser's speed cell paper
%(https://www.pnas.org/content/115/7/E1627/tab-figures-data) the firing
%rate was smoothed by 400ms gaussian filter. 

nframeSmoothDfof=round(0.4/interval);
gaussianWindowDfof=gausswin(nframeSmoothDfof,1);

dfofS = zeros(size(dfof_sig));
for jj = 1:size(dfof_sig,2)
    dfofS(:,jj) = gaussianSmoothWithNan(dfof_sig(:,jj),gaussianWindowDfof);
end
 useDfof=dfofS(i,:);
useDfof=nanmean(useDfof,2); 

%%
% load results of all mice generated from above 
% control
% load('mice_all_dfof1.mat')
% load('mice_all_speed1.mat')

% inhibition
% load('mice_all_dfof.mat')
% load('mice_all_speed.mat')
numbins=60;
binWidth=60/numbins;
edges=0:binWidth:60;

durTime=15;% locmotion period: 15 seconds after locomotion onset
fre=15;% 15 Hz
stopTime=2;% stay still for 2s
%by session

% control
% locomotion period
mice_all_speedbin1=[];
mice_all_dfofbin1=[];
allMice1=[];
allMiceShuffle1=[];
% non-locomotion period
mice_all_speedbin2=[];
mice_all_dfofbin2=[];
allMice2=[];
allMiceShuffle2=[];
% combined period
mice_all_speedbin5=[];
mice_all_dfofbin5=[];
allMice5=[];
allMiceShuffle5=[];


shuffle=100;
for i=1:length(mice_all_speed1)

    eachmouseSpeed=mice_all_speed1{i};
    eachmousedfof=mice_all_dfof1{i};
    for ii=1:length(eachmouseSpeed) 
        eachdaySpeed=eachmouseSpeed{ii};
        eachdaydfof=eachmousedfof{ii};

 
       if ~isempty(eachdaydfof) 


           % combine periods
           score5=corr(eachdaySpeed,eachdaydfof,'row','complete');
             eachdaydfofShuffle5=[];
            for nShuffle=1:shuffle
                 order=randperm(length(eachdaydfof));
                eachdaydfofShuffle5=[eachdaydfofShuffle5,eachdaydfof(order)];
            end
           allMice5=[allMice5;score5]; 
           scoreShuffle5=corr(eachdaySpeed,eachdaydfofShuffle5,'row','complete')';
           allMiceShuffle5=[allMiceShuffle5;scoreShuffle5'];

             eachdaydfof=nanmean(eachdaydfof,2);% if data is per cell
            [~,sbins5]=histc(eachdaySpeed,edges);
            speedbin5=[];
            dfofbin5=[];
            for j=1:numbins
                speedbin5(j)=nanmean(eachdaySpeed(sbins5==j));
               dfofbin5(j)=nanmean(eachdaydfof(sbins5==j)); 
            end
               mice_all_speedbin5=[mice_all_speedbin5;speedbin5];
               mice_all_dfofbin5=[mice_all_dfofbin5;dfofbin5];


         
        speedLow=2;% unite: cm/s
        lowSpeed=find(eachdaySpeed<speedLow);
        isBreak = [true; diff(lowSpeed) ~= 1; true];
        startPos = find(isBreak(1:end-1));
        endPos   = find(isBreak(2:end)) - 1;
        blockLength = endPos - startPos + 1;
        keepBlock = blockLength >= fre*stopTime;
        keepMask = false(size(lowSpeed));
        
        for nBlock = find(keepBlock)'
            keepMask(startPos(nBlock):endPos(nBlock)) = true;
        end
        lowSpeed_final = lowSpeed(keepMask);
        lowSpeed=lowSpeed_final;
       if ~isempty(lowSpeed)
            breaks = find(diff(lowSpeed) >durTime*fre);
            lastIdx = [breaks; length(lowSpeed)];
            eachSpeed_init1=lowSpeed(lastIdx);    
            MM=durTime*fre;%exculde the adjacent locomotion onsets (15 seconds)
    
           deleIdx=[];
             for neachSpeed=1:length(eachSpeed_init1)
        
                if eachSpeed_init1(neachSpeed)+MM>length(eachdaySpeed) 
                   deleIdx=[deleIdx,neachSpeed];
                end  
             end
    
             if ~isempty(deleIdx)
                removeIdx=eachSpeed_init1(deleIdx(1)):length(eachdaySpeed);
                eachdaySpeed(removeIdx)=[];
                eachdaydfof(removeIdx)=[];
                eachSpeed_init1(deleIdx)=[];
             end
    
    
            locoPeriod = reshape(bsxfun(@plus, (0:MM)', eachSpeed_init1(:)'), 1, []);
             nonLocoPeriod=setdiff(1:length(eachdaySpeed),locoPeriod);

             eachdaySpeed1=eachdaySpeed(locoPeriod);
            eachdaydfof1=eachdaydfof(locoPeriod);
            
            score1=corr(eachdaySpeed1,eachdaydfof1,'row','complete');
             eachdaydfofShuffle1=[];
            for nShuffle=1:shuffle
                 order=randperm(length(eachdaydfof1));
                eachdaydfofShuffle1=[eachdaydfofShuffle1,eachdaydfof1(order)];
            end
           allMice1=[allMice1;score1]; 
           scoreShuffle1=corr(eachdaySpeed1,eachdaydfofShuffle1,'row','complete')';
           allMiceShuffle1=[allMiceShuffle1;scoreShuffle1'];

            eachdaySpeed2=eachdaySpeed(nonLocoPeriod);
            eachdaydfof2=eachdaydfof(nonLocoPeriod);
          
            score2=corr(eachdaySpeed2,eachdaydfof2,'row','complete');
             eachdaydfofShuffle2=[];
            for nShuffle=1:shuffle
                 order=randperm(length(eachdaydfof2));
                eachdaydfofShuffle2=[eachdaydfofShuffle2,eachdaydfof2(order)];
            end
           allMice2=[allMice2;score2]; 
           scoreShuffle2=corr(eachdaySpeed2,eachdaydfofShuffle2,'row','complete')';
           allMiceShuffle2=[allMiceShuffle2;scoreShuffle2'];

    
             eachdaydfof1=nanmean(eachdaydfof1,2);% if data is per cell
            [~,sbins1]=histc(eachdaySpeed1,edges);
            speedbin1=[];
            dfofbin1=[];
    
            for j=1:numbins
                speedbin1(j)=nanmean(eachdaySpeed1(sbins1==j));
               dfofbin1(j)=nanmean(eachdaydfof1(sbins1==j)); 
            end
    
              mice_all_speedbin1=[mice_all_speedbin1;speedbin1];
              mice_all_dfofbin1=[mice_all_dfofbin1;dfofbin1];
    
    
            eachdaydfof2=nanmean(eachdaydfof2,2);% if data is per cell
            [~,sbins2]=histc(eachdaySpeed2,edges);
            speedbin2=[];
            dfofbin2=[];
            for j=1:numbins
                speedbin2(j)=nanmean(eachdaySpeed2(sbins2==j));
               dfofbin2(j)=nanmean(eachdaydfof2(sbins2==j)); 
            end
    
               mice_all_speedbin2=[mice_all_speedbin2;speedbin2];
               mice_all_dfofbin2=[mice_all_dfofbin2;dfofbin2];
        end
       end
    end
end

% inhibition
% locomotion period
mice_all_speedbin3=[];
mice_all_dfofbin3=[];
allMice3=[];
allMiceShuffle3=[];
% non-locomotion period
mice_all_speedbin4=[];
mice_all_dfofbin4=[];
allMice4=[];
allMiceShuffle4=[];

% combined period
mice_all_speedbin6=[];
mice_all_dfofbin6=[];
allMice6=[];
allMiceShuffle6=[];



for i=1:length(mice_all_speed)

    eachmouseSpeed=mice_all_speed{i};
    eachmousedfof=mice_all_dfof{i};
    for ii=1:length(eachmouseSpeed) %change ii to separate the first 5 days and the last 3 days here 
        eachdaySpeed=eachmouseSpeed{ii};
        eachdaydfof=eachmousedfof{ii};

       if ~isempty(eachdaydfof) 
         
          % combine periods
           score6=corr(eachdaySpeed,eachdaydfof,'row','complete');
             eachdaydfofShuffle6=[];
            for nShuffle=1:shuffle
                 order=randperm(length(eachdaydfof));
                eachdaydfofShuffle6=[eachdaydfofShuffle6,eachdaydfof(order)];
            end
           allMice6=[allMice6;score6]; 
           scoreShuffle6=corr(eachdaySpeed,eachdaydfofShuffle6,'row','complete')';
           allMiceShuffle6=[allMiceShuffle6;scoreShuffle6'];

             eachdaydfof=nanmean(eachdaydfof,2);% if data is per cell
            [~,sbins6]=histc(eachdaySpeed,edges);
            speedbin6=[];
            dfofbin6=[];
            for j=1:numbins
                speedbin6(j)=nanmean(eachdaySpeed(sbins6==j));
               dfofbin6(j)=nanmean(eachdaydfof(sbins6==j)); 
            end
               mice_all_speedbin6=[mice_all_speedbin6;speedbin6];
               mice_all_dfofbin6=[mice_all_dfofbin6;dfofbin6];

        speedLow=2;% unite: cm/s
        lowSpeed=find(eachdaySpeed<speedLow);
        isBreak = [true; diff(lowSpeed) ~= 1; true];
        startPos = find(isBreak(1:end-1));
        endPos   = find(isBreak(2:end)) - 1;
        blockLength = endPos - startPos + 1;
        keepBlock = blockLength >= fre*stopTime;
        keepMask = false(size(lowSpeed));
        
        for nBlock = find(keepBlock)'
            keepMask(startPos(nBlock):endPos(nBlock)) = true;
        end
        lowSpeed_final = lowSpeed(keepMask);
        lowSpeed=lowSpeed_final;
        if ~isempty(lowSpeed)
            breaks = find(diff(lowSpeed) >durTime*fre);
            lastIdx = [breaks; length(lowSpeed)];
            eachSpeed_init1=lowSpeed(lastIdx);    
            MM=durTime*fre;%exculde the adjacent locomotion onsets (15 seconds)
    
           deleIdx=[];
             for neachSpeed=1:length(eachSpeed_init1)
        
                if eachSpeed_init1(neachSpeed)+MM>length(eachdaySpeed) 
                   deleIdx=[deleIdx,neachSpeed];
                end  
             end
    
             if ~isempty(deleIdx)
                removeIdx=eachSpeed_init1(deleIdx(1)):length(eachdaySpeed);
                eachdaySpeed(removeIdx)=[];
                eachdaydfof(removeIdx)=[];
                eachSpeed_init1(deleIdx)=[];
             end
    
    
            locoPeriod = reshape(bsxfun(@plus, (0:MM)', eachSpeed_init1(:)'), 1, []);
             nonLocoPeriod=setdiff(1:length(eachdaySpeed),locoPeriod);
             eachdaySpeed1=eachdaySpeed(locoPeriod);
            eachdaydfof1=eachdaydfof(locoPeriod);
            
          score1=corr(eachdaySpeed1,eachdaydfof1,'row','complete');
             eachdaydfofShuffle1=[];
            for nShuffle=1:shuffle
                 order=randperm(length(eachdaydfof1));
                eachdaydfofShuffle1=[eachdaydfofShuffle1,eachdaydfof1(order)];
            end
           allMice3=[allMice3;score1]; 
           scoreShuffle1=corr(eachdaySpeed1,eachdaydfofShuffle1,'row','complete')';
           allMiceShuffle3=[allMiceShuffle3;scoreShuffle1'];



            eachdaySpeed2=eachdaySpeed(nonLocoPeriod);
            eachdaydfof2=eachdaydfof(nonLocoPeriod);
    
             
            score2=corr(eachdaySpeed2,eachdaydfof2,'row','complete');
             eachdaydfofShuffle2=[];
            for nShuffle=1:shuffle
                 order=randperm(length(eachdaydfof2));
                eachdaydfofShuffle2=[eachdaydfofShuffle2,eachdaydfof2(order)];
            end
           allMice4=[allMice4;score2]; 
           scoreShuffle2=corr(eachdaySpeed2,eachdaydfofShuffle2,'row','complete')';
           allMiceShuffle4=[allMiceShuffle4;scoreShuffle2'];
    
    
             eachdaydfof1=nanmean(eachdaydfof1,2);% if data is per cell
            [~,sbins1]=histc(eachdaySpeed1,edges);
            speedbin1=[];
            dfofbin1=[];
    
            for j=1:numbins
                speedbin1(j)=nanmean(eachdaySpeed1(sbins1==j));
               dfofbin1(j)=nanmean(eachdaydfof1(sbins1==j)); 
            end
    
              mice_all_speedbin3=[mice_all_speedbin3;speedbin1];
              mice_all_dfofbin3=[mice_all_dfofbin3;dfofbin1];
    
    
            eachdaydfof2=nanmean(eachdaydfof2,2);% if data is per cell
            [~,sbins2]=histc(eachdaySpeed2,edges);
            speedbin2=[];
            dfofbin2=[];
            for j=1:numbins
                speedbin2(j)=nanmean(eachdaySpeed2(sbins2==j));
               dfofbin2(j)=nanmean(eachdaydfof2(sbins2==j)); 
            end
    
               mice_all_speedbin4=[mice_all_speedbin4;speedbin2];
               mice_all_dfofbin4=[mice_all_dfofbin4;dfofbin2];
          end
       end
    end
end

N=[1:40];
N1=[1:40];
mice_all_dfofbin1=mice_all_dfofbin1(:,N);
mice_all_dfofbin2=mice_all_dfofbin2(:,N1);
mice_all_dfofbin3=mice_all_dfofbin3(:,N);
mice_all_dfofbin4=mice_all_dfofbin4(:,N1);

mice_all_dfofbin5=mice_all_dfofbin5(:,N);
mice_all_dfofbin6=mice_all_dfofbin6(:,N1);

% plot activity with increasing speed
figure,hold on
subplot(131)
 p1=anovaRM2W_full_BH(mice_all_dfofbin1,mice_all_dfofbin3);
 p1=p1(1);
errorbar(N, nanmean(mice_all_dfofbin1,1),nansem(mice_all_dfofbin1,1),'Color',[0.7216, 0.3216, 0.6196]);hold on
errorbar(N, nanmean(mice_all_dfofbin3,1),nansem(mice_all_dfofbin3,1),'Color',[0.4118 0.7373 0.2706])
legend('control','inhibitor')
ylabel('DFOF (%)')
title(['loco period, p(anova)=',num2str(p1)])


subplot(132)
 p2=anovaRM2W_full_BH(mice_all_dfofbin2,mice_all_dfofbin4);
 p2=p2(1);
errorbar(N1, nanmean(mice_all_dfofbin2,1),nansem(mice_all_dfofbin2,1),'Color',[0.7216, 0.3216, 0.6196]);hold on
errorbar(N1, nanmean(mice_all_dfofbin4,1),nansem(mice_all_dfofbin4,1),'Color',[0.4118 0.7373 0.2706])
ylabel('DFOF (%)')
title(['nonLoco period, p(anova)=',num2str(p2)])
%saveas(gcf,'speedVSdfof_allCellsBySession_1binWidth_LocoNonloco1')
subplot(133)
 p3=anovaRM2W_full_BH(mice_all_dfofbin4,mice_all_dfofbin5);
 p3=p3(1);
errorbar(N1, nanmean(mice_all_dfofbin5,1),nansem(mice_all_dfofbin5,1),'Color',[0.7216, 0.3216, 0.6196]);hold on
errorbar(N1, nanmean(mice_all_dfofbin6,1),nansem(mice_all_dfofbin6,1),'Color',[0.4118 0.7373 0.2706])
ylabel('DFOF (%)')
title(['combined periods, p(anova)=',num2str(p3)])

% plot correaltion with speed: real vs. shuffle
figure;
subplot(131)
real1=nanmean(allMice1)-nanmean(allMice3);
shuffleDistr1=nanmean(allMiceShuffle1,1)-nanmean(allMiceShuffle3,1);
[f, xi] = ksdensity(shuffleDistr1);
plot(xi, f, 'k-', 'LineWidth', 2);
hold on;
CI = prctile((shuffleDistr1), [2.5 97.5]);

xline(CI(1), 'k--', 'LineWidth', 1);
xline(CI(2), 'k--', 'LineWidth', 1);
% Real correlation
xline(real1, 'r-', 'LineWidth', 2);
xlabel('Correlation');
ylabel('Probability density');
legend('Shuffle null', ...
       sprintf('Real  = %.3f', real1));
title('loco period')

subplot(132)
real2=nanmean(allMice2)-nanmean(allMice4);
shuffleDistr2=nanmean(allMiceShuffle2,1)-nanmean(allMiceShuffle4,1);
[f, xi] = ksdensity(shuffleDistr2);
plot(xi, f, 'k-', 'LineWidth', 2);
hold on;
CI = prctile((shuffleDistr2), [2.5 97.5]);

xline(CI(1), 'k--', 'LineWidth', 1);
xline(CI(2), 'k--', 'LineWidth', 1);
% Real correlation
xline(real2, 'r-', 'LineWidth', 2);
xlabel('Correlation');
ylabel('Probability density');
legend('Shuffle null', ...
       sprintf('Real  = %.3f', real2));
title('Non loco period')

subplot(133)
real3=nanmean(allMice5)-nanmean(allMice6);
shuffleDistr3=nanmean(allMiceShuffle5,1)-nanmean(allMiceShuffle6,1);
[f, xi] = ksdensity(shuffleDistr3);
plot(xi, f, 'k-', 'LineWidth', 2);
hold on;
CI = prctile((shuffleDistr3), [2.5 97.5]);

xline(CI(1), 'k--', 'LineWidth', 1);
xline(CI(2), 'k--', 'LineWidth', 1);
% Real correlation
xline(real3, 'r-', 'LineWidth', 2);
xlabel('Correlation');
ylabel('Probability density');
legend('Shuffle null', ...
       sprintf('Real  = %.3f', real3));
title('combined period')