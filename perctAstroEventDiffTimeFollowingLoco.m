
% This code is used to get percentage of astrocytic events occurring at different times following locomotion onset 

% load data from each imaging session
durTime=10;%  unit:sec, astrocytic activity always goes back to baseline within 10 sseconds
stopTime=2;% unit:sec, quiescent time (<2cm/s) before loomotion
smoothDgr=4;

load('abfFake.mat')
Y = abfFake.y;
R=find(abfFake.rewardIdx);

tracklength=1000;
speed=diff(Y);
junction=find(speed<-tracklength*0.2);

endpoints1=[junction' length(Y)]';
startpoints1=[(junction+1)];

startpoints=startpoints1(diff(startpoints1)>1);

startpoints=[startpoints' startpoints1(end)]';

endpoints=endpoints1(diff([1 endpoints1'])>1);
endpoints=endpoints(2:end);
if length(startpoints)>length(endpoints)
    startpoints(end)=[];
end

name='dfof_sig*';
f=dir(name);
for n=1:size(f,1)
    load(f(n).name);
end

%for astrocyte
 load('roiIdxUse.mat')
dfof_sig=dfof_sigNEW(:,roiIdxUse);% use new dfof_sig for astrocyte 


T=abfFake.t;
fre=round(1/mean(diff(abfFake.t)));

alldfof=[];
allY=[];
allS=[];
for k=1:length(startpoints)-1% remove the last lap
    lap=[startpoints(k):1:endpoints(k)];
    YY=Y(lap);
    TT=T(lap);
    dfoflap=dfof_sig(lap,:);
    s=[0;diff(YY)./diff(TT)];
    rdx=intersect(lap,R);  
    s=smoothdata(s,'gaussian',smoothDgr);
     allY=[allY;YY];
    alldfof=[alldfof;dfoflap];
    allS=[allS;s];
end


lowSpeed=find(allS<2);
lowSpeed(1)=[];
isBreak = [true; diff(lowSpeed) ~= 1; true];
startPos = find(isBreak(1:end-1));
endPos   = find(isBreak(2:end)) - 1;
blockLength = endPos - startPos + 1;
keepBlock = blockLength >= fre*stopTime;
keepMask = false(size(lowSpeed));

for i = find(keepBlock)'
    keepMask(startPos(i):endPos(i)) = true;
end
lowSpeed_final = lowSpeed(keepMask);
lowSpeed=lowSpeed_final;
      

breaks = find(diff(lowSpeed) >durTime*fread);
lastIdx = [breaks; length(lowSpeed)];
eachSpeed_init1=lowSpeed(lastIdx);

 MM=durTime*fre;%exculde the adjacent locomotion onsets
 deleIdx=[];
for i=1:length(eachSpeed_init1)
    if eachSpeed_init1(i)+MM>length(allS)
      deleIdx=[deleIdx,i];
    end
end
eachSpeed_init1(deleIdx)=[];
run_init_indicesAll=eachSpeed_init1;
[sigTransLocomotion]=locomotionDrivenAstrocyteActivity11(eachSpeed_init1,alldfof,allY,allS);
% mice_all_sigTransLocomotion{o}=sigTransLocomotion;        
%save('mice_all_sigTransLocomotion.mat','mice_all_sigTransLocomotion')

%% plot
% load results of all mice generated from above 
% load('mice_all_sigTransLocomotion1.mat')% control:saline
% load('mice_all_sigTransLocomotion.mat')% inhibition:DCZ

synTime=10;% unit: second
edges=0:0.5:synTime;
mice_all_AUC_delay1=[];
mice_all_AUC_delay=[];
fre=30;% imaging frequency
for i=1:length(mice_all_sigTransLocomotion)
    eachDay1=mice_all_sigTransLocomotion1{i};
     eachDay=mice_all_sigTransLocomotion{i};

       sigAuc1=eachDay1.AUCByEvent; 
       delay1=eachDay1.toStartByEvent;
       perctlAUC_delay1=cell(1,length(edges)-1);

       for n=1:length(delay1) 
            for m=1:length(edges)-1 
                if delay1(n)>edges(m) && delay1(n)<=edges(m+1)
                  perctlAUC_delay1{m}=[perctlAUC_delay1{m};sigAuc1(n)];     
                 end
            end
        end
         L1= cellfun(@length, perctlAUC_delay1);% number of events in each time bin
         M1= L1/length(delay1)*100;   % percentage of events number in each time bin
        mice_all_AUC_delay1=[mice_all_AUC_delay1;M1];

       sigAuc=eachDay.AUCByEvent; 
       delay=eachDay.toStartByEvent;
       perctlAUC_delay=cell(1,length(edges)-1);
        for n=1:length(delay) 
            for m=1:length(edges)-1 
                if delay(n)>edges(m) && delay(n)<=edges(m+1)
                  perctlAUC_delay{m}=[perctlAUC_delay{m};sigAuc(n)];     
                 end
            end
        end
         L= cellfun(@length, perctlAUC_delay);% number of events in each time bin
         M= L/length(delay)*100;   % percentage of events number in each time bin
        mice_all_AUC_delay=[mice_all_AUC_delay;M];

end

binLength=1:size(mice_all_AUC_delay,2);
[r,p]=corr(nanmean(mice_all_AUC_delay,1)',binLength','rows','complete');

[~,pp]=ttest(mice_all_AUC_delay1,mice_all_AUC_delay);
locP=find(pp<=0.05);
figure,
errorbar(nanmean(mice_all_AUC_delay1,1),nansem(mice_all_AUC_delay1,1),'Color',"#6B686B");hold on
errorbar(nanmean(mice_all_AUC_delay,1),nansem(mice_all_AUC_delay,1),'Color',"#72BF46");hold on

ylabel('Percentage of event (%)')
xlabel('Time (s), binwidth=0.5s')
VVP=nanmean(mice_all_AUC_delay1,1)+nansem(mice_all_AUC_delay1,1);
plot(locP,VVP(locP),'r.','MarkerSize',12)
legend('saline','DCZ','significance')
%title(['p(corr)=', num2str(p),'; r= ', num2str(r)])
%saveas(gcf,'delay_AUC_syn')
axis square
%%
function [sigTransLocomotion]=locomotionDrivenAstrocyteActivity11(run_init_indicesAll,dfof_sig,Y,SS)

% this code to calculate 1) the time between initial locomotion onset and
% onset/offset of astrocytic sigTrans. 2) locomotion-induced activity (peakAmp, mean DFOF and AUC)
% only focus those events starting and ending within the adjacent initial locomotion
% inputs:
% 1.run_init_indicesAll: the time points of initial locomotion  
% 2.dfof_sig: temporal activity

% output:
%1.sigTransLocomotion.toStartByEvent: time between initial locomotion and onset of
%astrocytic sigTrans, every single event of all cells
%2.sigTransLocomotion.toEndByEvent=toEndByEvent: time between initial locomotion and offset of
%astrocytic sigTrans, every single event of all cells
%3.sigTransLocomotion.toStartByCell: time between initial locomotion and onset of
%astrocytic sigTrans, average all events of a cell
%4.sigTransLocomotion.toEndByCell: time between initial locomotion and offset of
%astrocytic sigTrans, average all events of a cell
%5.sigTransLocomotion.sigTranAct: dfof_sig between adjacent initial locomotion
%6.sigTransLocomotion.speed: speed between adjacent initial locomotion
%7.sigTransLocomotion.AUCByEvent: area under curve (integrated activity) of the 1st astrocytic sigTrans(locomotion driven) between adjacent initial locomotion
%8.sigTransLocomotion.meanDfofByCell: mean dfof_sig of the 1st astrocytic sigTrans(locomotion driven) between adjacent initial locomotion
%9.sigTransLocomotion.peakAmpByCell: peak amplitude of the 1st astrocytic sigTrans(locomotion driven) between adjacent initial locomotion


load('abfFake.mat')
fre=round(1/mean(diff(abfFake.t)));
% Y = abfFake.y;
% SS=diff([0;Y]);

toStartByCell=[];
toStartByEvent=[];
toEndByCell=[];
toEndByEvent=[];

meanDFOFByCell=[];
peakAmpByCell=[];


sigAct_AUC=[];
sigTranAct={};
speed={};
for nCell=1:size(dfof_sig,2)
    eachCell=dfof_sig(:,nCell);
    toStartPerCell=[];
    toEndPerCell=[];
    meanDFOFPerCell=[];
    peakAmpPerCell=[];    
    for nFrames=1:length(run_init_indicesAll)-1
        gap=run_init_indicesAll(nFrames):run_init_indicesAll(nFrames+1);
        gapAct=eachCell(gap);
        S=SS(gap);
        if length(find(gapAct>0))>0
            gapAct=smoothdata(gapAct,'gaussian',10);% concatenate the very close fragments which are most likely as a single sigTrans
            valid = gapAct>0;
            d = diff([false valid' false]);   
            startIdx = find(d == 1);
            endIdx   = find(d == -1) - 1;
           if startIdx(1)>2 &&  endIdx(end)< length(gap)% only calculate sigTrans happend between adjacent initial locs incase the sigTrans driven by previous loc 

              toStart=startIdx(1)/fre;
              toEnd=endIdx(1)/fre;  
                  
              sigAct=gapAct(startIdx(1):endIdx(1));
              sigActAuc=trapz(sigAct)*abfFake.t(2);

              sigAct_AUC=[sigAct_AUC;sigActAuc];% integrated activity
              toStartPerCell=[toStartPerCell;toStart];
              toEndPerCell=[toEndPerCell;toEnd];

              meanDFOFPerCell=[meanDFOFPerCell;sigAct];
              peakAmpPerCell=[peakAmpPerCell;max(sigAct)];

              toStartByEvent=[toStartByEvent;toStart];
              toEndByEvent=[toEndByEvent;toEnd];
              sigTranAct=[sigTranAct;gapAct];
              speed=[speed;S];              
           end
        end

    end
    if ~isempty(toStartPerCell)
       toStartByCell=[toStartByCell;mean(toStartPerCell)];
       toEndByCell=[toEndByCell;mean(toEndPerCell)];

       meanDFOFByCell=[meanDFOFByCell;mean(meanDFOFPerCell)];
       peakAmpByCell=[peakAmpByCell;mean(peakAmpPerCell)];

    end
end

sigTransLocomotion.toStartByEvent=toStartByEvent;
sigTransLocomotion.toEndByEvent=toEndByEvent;
sigTransLocomotion.toStartByCell=toStartByCell;
sigTransLocomotion.toEndByCell=toEndByCell;
sigTransLocomotion.sigTranAct=sigTranAct;
sigTransLocomotion.speed=speed; 
sigTransLocomotion.AUCByEvent=sigAct_AUC;
sigTransLocomotion.meanDfofByCell=meanDFOFByCell;
sigTransLocomotion.peakAmpByCell=peakAmpByCell;
% figure,sgtitle('By cell')
% subplot(121)
% histogram(toStartByCell)
% xlabel('Time (s)')
% title('Start time')
% subplot(122)
% histogram(toEndByCell)
% xlabel('Time (s)')
% title('End time')
% 
% figure,sgtitle('By event')
% subplot(121)
% histogram(toStartByEvent)
% xlabel('Time (s)')
% title('Start time')
% subplot(122)
% histogram(toEndByEvent)
% xlabel('Time (s)')
% title('End time')

end