% This code is used to get percentage of active cells at different speeds
% the method is cited from paper 'Distinct speed dependence of entorhinal island and ocean cells, including respective grid cells'

% load data from each imaging session to generate percent of active neurons and speed


name='dfof_sig*';
f=dir(name);

for n=1:size(f,1)
    load(f(n).name);
end
load('abfFake.mat')
Y = abfFake.y; 
T=abfFake.t;
fre=round(1/T(2));

tracklength=1000;
speed=diff(Y);
junction=find(speed<-tracklength*0.2); 
endpoints1=[junction' length(Y)]';
startpoints1=[(junction+1)];        
startpoints=startpoints1(diff(startpoints1)>1);      
startpoints=[startpoints' startpoints1(end)]';
startpoints=[1 startpoints']';% add the 1st lap
endpoints=endpoints1(diff([1 endpoints1'])>1);       
if length(startpoints)>length(endpoints); 
    startpoints(end)=[];
end  

% get rid of frames during telepotation
allS=[];
alldfof=[];
for i=1:length(startpoints);% remove the last lap
    lap=[startpoints(i):1:endpoints(i)];
    YY=Y(lap);
    TT=T(lap);
    dfoflap=dfof_sig(lap,:);
    s=[0;diff(YY)./diff(TT)];% cm/s     
    allS=[allS;s];
    alldfof=[alldfof;dfoflap];       
end   

%pick up the first 10000 frames (15Hz)
timeWindow=[1:10000];
alldfof=alldfof(timeWindow,:);
allS=allS(timeWindow);

% get rid of frames when mouse runing speed is below the lowSpeed
lowSpeed=0;
alldfof=alldfof(allS>lowSpeed,:);
allS=allS(allS>lowSpeed);

alldfof(alldfof~=0)=1;% for compute the percentage
bin_size = 0.5; % binned time window (s),for calculating population speed modulation
samples_per_bin = round(bin_size * fre);     
% Ensure arrays are oriented correctly
allS= allS(:)';  % Row vector
[nTimePoints,nCells] = size(alldfof);
% Trim data to full bins
nBins = floor(length(allS) / samples_per_bin);
allS = allS(1 : nBins * samples_per_bin);
alldfof =alldfof(1 : nBins * samples_per_bin,:);      
% Reshape for binning
allS_reshaped = reshape(allS, samples_per_bin, nBins);       % [samples/bin × nBins]
alldfof_reshaped = reshape(alldfof, nCells, samples_per_bin, nBins); % [nCells × samples/bin × nBins]      
% 1. Average speed per bin
binned_speed = nanmean(allS_reshaped, 1);    % 1 × nBins       
% 2. Percentage of active cells per bin
% - a cell is "active" if it fires at least once in the bin
active_cells_per_bin = squeeze(any(alldfof_reshaped, 2));     % [nCells × nBins]
percent_active_cells = sum(active_cells_per_bin, 1) / nCells * 100;   % 1 × nBins

% mice_all_dfofRate{o}{u}=percent_active_cells;
% mice_all_speed{o}{u}= binned_speed;
%%
% load results of all mice generated from above 
% control
% load('mice_all_dfofRate1.mat')
% load('mice_all_speed1.mat')

% inhibition
% load('mice_all_dfofRate.mat')
% load('mice_all_speed.mat')


numbins=60;
binWidth=60/numbins;
edges=0:binWidth:60;

%control
mice_all_speedbin1=[];
mice_all_dfofRatebin1=[];
for i=1:length(mice_all_speed1)
    eachmouseSpeed=mice_all_speed1{i};
    eachmousedfofRate=mice_all_dfofRate1{i};
    for ii=1:length(eachmouseSpeed) %change ii to separate the first 5 days and the last 3 days here 
        eachdaySpeed=eachmouseSpeed{ii};
        eachdaydfofRate=eachmousedfofRate{ii};
        [~,sbins]=histc(eachdaySpeed,edges);
      if length(eachdaydfofRate)==length(eachdaySpeed)% for speed and speed negative cells because there could be no or only 1 cell in a session using uniformed threshold
         speedbin=[];
         dfofRatebin=[];
        for j=1:numbins
            speedbin(j)=nanmean(eachdaySpeed(sbins==j));
            dfofRatebin(j)=nanmean(eachdaydfofRate(sbins==j)); 
        end
      end
       mice_all_speedbin1=[mice_all_speedbin1;speedbin];
       mice_all_dfofRatebin1=[mice_all_dfofRatebin1;dfofRatebin];
    end
end

%inhibition
mice_all_speedbin=[];
mice_all_dfofRatebin=[];
for i=1:length(mice_all_speed)
    eachmouseSpeed=mice_all_speed{i};
    eachmousedfofRate=mice_all_dfofRate{i};
    for ii=1:length(eachmouseSpeed) %change ii to separate the first 5 days and the last 3 days here 
        eachdaySpeed=eachmouseSpeed{ii};
        eachdaydfofRate=eachmousedfofRate{ii};
        [~,sbins]=histc(eachdaySpeed,edges);
      if length(eachdaydfofRate)==length(eachdaySpeed)% for speed and speed negative cells because there could be no or only 1 cell in a session using uniformed threshold
         speedbin=[];
         dfofRatebin=[];
        for j=1:numbins
            speedbin(j)=nanmean(eachdaySpeed(sbins==j));
            dfofRatebin(j)=nanmean(eachdaydfofRate(sbins==j)); 
        end
      end
       mice_all_speedbin=[mice_all_speedbin;speedbin];
       mice_all_dfofRatebin=[mice_all_dfofRatebin;dfofRatebin];
    end
end

N=[1:22];% get rid of the very high speed
mice_all_dfofRatebin1=mice_all_dfofRatebin1(:,N);
mice_all_dfofRatebin=mice_all_dfofRatebin(:,N);

mice_all_speedbin1=mice_all_speedbin1(:,N);
mice_all_speedbin=mice_all_speedbin(:,N);

figure,hold on
errorbar(N, nanmean(mice_all_dfofRatebin1,1),nansem(mice_all_dfofRatebin1,1),'r')
errorbar(N, nanmean(mice_all_dfofRatebin,1),nansem(mice_all_dfofRatebin,1),'g')
legend('control','inhibitor')
xlabel('Speed (cm/s)')
ylabel('Prop. active (%)')

 xticks([1 10 19])
 xticklabels({'0','12','22'})


%correaltion with speed
% control
allMice1=[];
allMiceShuffle1=[];
shuffle=1000;
for i=1:size(mice_all_dfofRatebin1,1) 

    eachdaySpeed=mice_all_speedbin1(i,:)';
    eachdaydfof=mice_all_dfofRatebin1(i,:)';

       score=corr(eachdaySpeed,eachdaydfof,'row','complete');

       eachdaydfofShuffle=[];
      for nShuffle=1:shuffle
          order=randperm(length(eachdaydfof));
          eachdaydfofShuffle=[eachdaydfofShuffle,eachdaydfof(order)];
      end
       allMice1=[allMice1;score];
       scoreShuffle=corr(eachdaySpeed,eachdaydfofShuffle,'row','complete')';
       allMiceShuffle1=[allMiceShuffle1;scoreShuffle'];

end

% inhibition
allMice=[];
allMiceShuffle=[];
for i=1:size(mice_all_dfofRatebin,1) 

    eachdaySpeed=mice_all_speedbin(i,:)';
    eachdaydfof=mice_all_dfofRatebin(i,:)';

       score=corr(eachdaySpeed,eachdaydfof,'row','complete');

       eachdaydfofShuffle=[];
      for nShuffle=1:shuffle
          order=randperm(length(eachdaydfof));
          eachdaydfofShuffle=[eachdaydfofShuffle,eachdaydfof(order)];
      end
       allMice=[allMice;score];
       scoreShuffle=corr(eachdaySpeed,eachdaydfofShuffle,'row','complete')';
       allMiceShuffle=[allMiceShuffle;scoreShuffle'];

end

% difference in correlation
AA=(nanmean(allMice1)-nanmean(allMice));
BB=nanmean(allMiceShuffle1,1)-nanmean(allMiceShuffle,1);
percentage = 100 * sum(BB > AA) / 1000;

figure;
[f, xi] = ksdensity(nanmean(allMiceShuffle,1));

plot(xi, f, 'k-', 'LineWidth', 2);
hold on;
CI = prctile(nanmean(allMiceShuffle,1), [2.5 97.5]);

xline(CI(1), 'k--', 'LineWidth', 1);
xline(CI(2), 'k--', 'LineWidth', 1);
% Real correlation
xline(nanmean(allMice), 'r-', 'LineWidth', 2);

xlabel('Correlation');
ylabel('Probability density');

legend('Shuffle null', ...
       sprintf('Real  = %.3f', nanmean(allMice)));

title(['p=', num2str(percentage)])
