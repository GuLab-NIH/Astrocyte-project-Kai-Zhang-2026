function [rewardSeg,lickSeg,positionSeg,timeSeg] = allRBRVirmenData(logPath,startTrack,stopTrack)
%modified from here:
%Z:\papers\2025RewardOptogenetics\stopInOutStimZone\dualAllSessionsNoRemoveAllTrial\within_ouside_calculation_all_5cm_yg3StimStartEndLickNoRemove2.m
%

% This script is a function used for predictive licking


%% (2) load data
logData = readLog(logPath);

%% (3) retrieve the stimulation trial numbers and stimulation state

% TIME = (logData(:,1)-logData(1,1))*24*60;
% start = find(logData(:,3)==0);
% segment = diff(start);
% realstart = find(segment>300);
% StartIdx = start(realstart);


% get rid of track start and end to eliminate edge effect
yy=logData(:,3); 
temporalIdxUse = ((yy>=startTrack) + (yy<=stopTrack)) == 2;    
logData=logData(temporalIdxUse,:);

TIME = (logData(:,1)-logData(1,1))*24*60;
start = find(logData(:,3)<startTrack+5);
segment = diff(start);
realstart = find(segment>300);
StartIdx = start(realstart);


positionSeg={};
rewardSeg={};
 lickSeg={};
 timeSeg={};

for i = 1:length(StartIdx)-1 % didn't count the last run
    positionSeg{i} = logData(StartIdx(i):StartIdx(i+1)-1,3);
    rewardSeg{i} = logData(StartIdx(i):StartIdx(i+1)-1,8);
    lickSeg{i} = logData(StartIdx(i):StartIdx(i+1)-1,9);
    % state_segment{i} = state_all(StartIdx(i):StartIdx(i+1)-1);
    timeSeg{i} = TIME(StartIdx(i):StartIdx(i+1)-1);
    
    [M,I] = max([positionSeg{i}]);
    positionSeg{i} = [positionSeg{i}(1:I)];
    rewardSeg{i} = [rewardSeg{i}(1:I)];
    lickSeg{i} = [lickSeg{i}(1:I)];
    % state_segment{i} = [state_segment{i}(1:I)];
    timeSeg{i} = [timeSeg{i}(1:I)];
    
end  

% %% BY YG
% positionSeg=Position_Segment(find(stimulation==1));
% timeSeg=time_segment(find(stimulation==1));
% lickSeg=Lick_segment(find(stimulation==1));
% rewardSeg=Reward_segment(find(stimulation==1));
% 
% idxStim=find(stimulation==1);
% 
% positionSegBefore=Position_Segment(idxStim(1)-10:idxStim(1)-1);
% timeSegBefore=time_segment(idxStim(1)-10:idxStim(1)-1);
% lickSegBefore=Lick_segment(idxStim(1)-10:idxStim(1)-1);
% rewardSegBefore=Reward_segment(idxStim(1)-10:idxStim(1)-1);
% 
% positionSegAfter=Position_Segment(idxStim(end)+1:idxStim(end)+10);
% timeSegAfter=time_segment(idxStim(end)+1:idxStim(end)+10);
% lickSegAfter=Lick_segment(idxStim(end)+1:idxStim(end)+10);
% rewardSegAfter=Reward_segment(idxStim(end)+1:idxStim(end)+10);
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 
% % calculate how many sections of no-stim and stim runs
% no_stim_trial = find(stimulation<1);
% stim_trial = find(stimulation>0);
% last_run = 0;
% if last_run>0
%     no_stim_trial(no_stim_trial>last_run) = [];
%     stim_trial(stim_trial>last_run) = []; % stim_trials are the trials used for analysis
% end
% 
% 
% %% (4) Calculate the speed within and outside the stim zone (Reward zone excluded)
% vel_within_stim=[];
% vel_outside_stim=[];
% 
% stimZoneIdxAll={};
% stimZoneLengthAll={};
% for i = 1:length(stim_trial)
%     disp(i)
% %     trial_num = stim_trial(i);
% %     place = [Position_Segment{trial_num}];
% %     stim_state = [state_segment{trial_num}];
% %     stim_state(place>=366-60)=-1;%rempving the area too close to the reward
% %     stim_state(1) = [];
% %     
% %     vel = [Velocity_Segment{trial_num}]';
% %     if length(stim_state) - length(vel) ~=0
% %         difference = length(stim_state) - length(vel);
% %         stim_state(1:difference) =[];
% %     end
% %     vel_within_stim{i} = vel(stim_state>0);
% %     vel_outside_stim{i} = vel(stim_state==0);    
% 
% 
%  trial_num = stim_trial(i);
%     place = [Position_Segment{trial_num}];
%     stim_state = [state_segment{trial_num}];
%     % stim_state(place>=366-60)=-1;
%     stim_state(place<=4)=-1;%random never occured to 0-4cm
%     stim_state(1) = [];
% 
%     %lick = [Lick_segment{trial_num}];
%     position = [Position_Segment{trial_num}];
% %     lick(isnan(lick))=0;
% %     stim_location = round(position(stim_state>0));
%     stim_location=position(stim_state>0);%real positino without rounding
% 
%     stim_locationRealIdx=find(stim_state>0);%yg: stim locations
% 
%     %% added by YG
%     stim_LocationRealIdxZone=contiguous([1;diff(stim_locationRealIdx)],1);
%      stim_LocationRealIdxZone= stim_LocationRealIdxZone{1,2};
%      allIdx=[1:1:length(stim_state)];
%      stim_LocationRealIdxZone2=stim_locationRealIdx(stim_LocationRealIdxZone);    
%      stimZoneIdxAll{i}=stim_LocationRealIdxZone2;
% %above: added by YG
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%     start_stim_diff = diff(stim_location);
%     stim_start_idx = find(start_stim_diff>20)+1;%this 20 cm distance is ok for 5cm random because they were set to be 45 cm apart already
%     stim_start_idx = [1; stim_start_idx];
% 
%     stim_start = stim_location(stim_start_idx);%this is location
%     % stim_start(stim_start>=366-60) = [];
%     stim_end=[];%this is location
% 
%     for ii=1:length(stim_start);
%         if ii~=length(stim_start);
%         stim_end(ii)=stim_location(stim_start_idx(ii+1)-1);
%         stim_end_idx(ii)=stim_start_idx(ii+1)-1;
%         else
%             % stim_end(ii)=min([max(stim_location) 366-60]);
%              stim_end(ii)=max(stim_location);
%         end
%     end
%     stimZoneLengthAll{i}=stim_end'-stim_start;%by YG
% 
%     stimLength=sum(stim_end-stim_start');
%     stimTime=1/60*length(find(stim_state>0));%in second, because 60hz per samble
%     vel_within_stim(i)=stimLength/stimTime;
% 
%     % noStimLength=366-60-4-stimLength;
%      noStimLength=366-4-stimLength;
%     noStimTime=1/60*length(find(stim_state==0));
%      vel_outside_stim(i)=noStimLength/noStimTime;




% mean_vel_within = nanmean(vel_within_stim);
% mean_vel_outside = nanmean(vel_outside_stim);
% % disp('outside and within speed')
% [mean_vel.outside_stim mean_vel.within_stim]
% save('within_outside_speed.mat','mean_vel')


% %% (5) calculate licking within and outside the stimulation zone (reward zone excluded)
% for i = 1:length(stim_trial)
%     trial_num = stim_trial(i);
%     place = [Position_Segment{trial_num}];
%     stim_state = [state_segment{trial_num}];
%     stim_state(place>=366-60)=-1;
%         stim_state(place<=4)=-1;%random never occured to 0-4cm
%     stim_state(1) = [];
% 
%     lick = [Lick_segment{trial_num}];
%     position = [Position_Segment{trial_num}];
%     lick(isnan(lick))=0;
% %     stim_location = round(position(stim_state>0));
%     stim_location=position(stim_state>0);%real positino without rounding
%     start_stim_diff = diff(stim_location);
%     stim_start_idx = find(start_stim_diff>20)+1;%this 20 cm distance is ok for 5cm random because they were set to be 45 cm apart already
%     stim_start_idx = [1; stim_start_idx];
%     stim_start = stim_location(stim_start_idx);
%     stim_start(stim_start>=366-60) = [];
%     stim_end=[];
% 
%     for ii=1:length(stim_start);
%         if ii~=length(stim_start);
%         stim_end(ii)=stim_location(stim_start_idx(ii+1)-1);
%         else
%             stim_end(ii)=min([max(stim_location) 366-60]);
%         end
%     end
% 
% 
%     if ~isempty(find(lick>0))
%         n=contiguous(lick,[1]); %find contiguous 1
%         nn=n{1,2};
%         lickIdx=nn(:,1);%%%%%%%%%%%%%%%%%%%licking indices
%         yLick=position(lickIdx);%y position of licking
%         yLick(yLick>=366-60) = [];
%          yLick(yLick<=4) = [];
%         Lick_within_stim(i) = 0;
%         for j = 1:length(stim_start)%10
%             for k = 1:length(yLick)
%     %             if yLick(k) >vr.RanPos{stim_trial(i)}(j) && yLick(k) < vr.RanPos{stim_trial(i)}(j)+10
% %                 if yLick(k) >stim_start(j) && yLick(k) < stim_start(j)+5 %should be changed to 5 for three cue random, shoudl be 15 for BR random
%                 if yLick(k) >stim_start(j) && yLick(k) < stim_end(j) %should be changed to 5 for three cue random, shoudl be 15 for BR random
% 
% Lick_within_stim(i) = Lick_within_stim(i) +1;
%                 end
%             end
%         end
%         Lick_outside_stim(i) = length(yLick) - Lick_within_stim(i);
% 
% 
%         num_stim = find(diff(stim_location)>2);
%         num_stim1 = length(num_stim)+1;% should be length(num_stim)+1
%         totalDistansceStim=sum(stim_end'-stim_start);
%         meanLick_within_stim(i) = Lick_within_stim(i)/totalDistansceStim;%10 should be changed to 5 for the random of 5cm at cues, should be changed to 15 for the 15cm random
%         meanLick_outside_stim(i) = Lick_outside_stim(i)/(366-60-4-totalDistansceStim);
%     else
%         meanLick_within_stim(i) = 0;
%         meanLick_outside_stim(i) = 0;
%     end
% end
% mean_lick_within = nanmean(meanLick_within_stim);
% mean_lick_outside = nanmean(meanLick_outside_stim);
% 
% % disp('outside and within licks')
% % [mean_lick.outside_stim mean_lick.within_stim ]
% % save('within_outside_licks.mat','mean_lick')

end
