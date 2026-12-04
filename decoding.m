
% This code is used plot decding performance between astrocytes and neurons

% load data from each imaging session
name='dfof_*';
fn= dir(name);
for i=1:size(fn,1)
    load(fn(i).name);
end
 
load('abf.mat')
trackLength = 1000;
binWidth = 5;
% binErrorThresh = 2;
runCue = 1;
nItr = 100;
nSubCell = 25;
decdPos = decodingNEW_Kai(dfof_sig,abf,trackLength,binWidth,nItr,nSubCell);

perCorrected=decdPos.perCorrectRemove;   

% load decoding results of all mice generated from above 
% load('mice_all_perCorrected1.mat')% astrocytes
% load('mice_all_perCorrected.mat')% neurons

% plot

allMice1=zeros(length(mice_all_perCorrected1),8);
allMice=zeros(length(mice_all_perCorrected),8);

for i=1:length(mice_all_perCorrected)
    allMice1(i,:)=cell2mat(mice_all_perCorrected1{i});
    allMice(i,:)=cell2mat(mice_all_perCorrected{i});

end

days=[1:size(allMice,2)-1]';
[~,p2]=corr(nanmean(allMice(:,2:end))',days);


[~,p1]=corr(nanmean(allMice1(:,2:end))',days);

[p3,~,~,effectSize]=anovaRM2W_full_BH(allMice1,allMice);
p3=p3(1);


figure,hold on
errorbar((0:size(allMice1,2)-1),nanmean(allMice1,1),nansem(allMice1,1),'-r')
errorbar((0:size(allMice,2)-1),nanmean(allMice,1),nansem(allMice,1),'-g')
xlabel('Days')
ylabel('Percentage corrected (%)')
title(['Learning, p(anova)=',num2str(p3),', Astrocyte: p=',num2str(p1),', r= ',num2str(r1), '; Neuron: p=',num2str(p2), ', r= ',num2str(r2)])
legend('Astrocyte', 'Neuron')
%% 
function decdPos = decodingNEW_Kai(dfof_sig,abf,trackLength,binWidth,nItr,nSubCell)
% Decodes spatial postion in even laps (test) based on odd laps (template)
% using neuronal activity. The training matrix is generated for the odd
% laps (n cells x all spatial bins). Columns of the test matrix (n cell x
% all frames of even laps) are correlated to each training column. The
% spatial bin with the highest correlation is the decoded position.
% Decoding error is the absoluste distance between each decoded bin and
% real bin. Code is based on decoding.m and decoding_cue.m.
%
% Based on the method in this paper:
%   https://www.sciencedirect.com/science/article/pii/S0896627321006929
% Description in the paper:
%   "To decode position and context from neuronal activity data. We first
%   split every dataset in two interleaved halves of template- and testing
%   runs, respectively. Templates for population-vector based decoding were
%   generated using the template runs by calculating the mean activity for
%   each 5 cm bin on linear track A and B. The first and last bins on each
%   track were omitted to mitigate potential errors due to small
%   inhomogeneities in running speed, resulting in a total of 144 bins
%   across both contexts. We then averaged neuronal activity from the
%   testing data and calculated population activity vectors for each 100 ms
%   bin. We then computed the Pearson correlation value for each of those
%   population vectors with the template population vectors for each
%   position. The most likely decoded location was then determined as the
%   spatial bin that had the highest correlation with the population
%   activity at a given time."
%
% Inputs:
%   dfof - activity data (frame x cell). Data is not temporally downsampled
%       because frame rate is 15Hz. Normally dfof is used rather than
%       dfof_sig
%   abf - activity behavior file. abf.y (y position) should have the same
%       number of samples as dfof
%   trackLength - length of track in cm
%   binSize - size of spatial bins for position conversion. Default is 5cm
%   nItr - number of decoding iterations to perform. Default is 100
%   nSubCell - number of cells to sample during an iteration. Position and
%       cue decoding use the same sets of random cells. Default is 30
%
% Outputs:
%   decdPos.dfofTest: dfof_sig of the test data. Each column is one cell
%   decdPos.tempBins: bins included as a template. The first and last bins of
%       the track are removed.
%   decdPos.avgTempUse: template used for decoding. For each cell (column),
%       this is the activity across all template runs
%   decdPos.testYBins: real y bins of each test data point
%   decdPos.decodeYBins: decoded y bins of each test data point
%   decdPos.error: absolute errors in bins
%   decdPos.meanError: mean error (mean of decd.error) in cm
%   decdPos.perCorrect: percentage of correctly decoded track bins. Here
%   "correct" means error<=2.
%   decdPos.percorrBinTrack: percentage of correctly decoded bins as
%    function of track location
%%

% 
% name='dfof_sig*';
% fn= dir(name);
% load(fn.name);
% 
% load('abf.mat')
% trackLength = 1000;
% binWidth = 5;
% binErrorThresh = 2;
% runCue = 1;
% nItr = 100;
% yLimits = [0 trackLength];

% set random seed
rng(42)
stream = RandStream('CombRecursive', 'Seed', 2);
savedState = stream.State;

% % start parallel pool
% if isempty(gcp('nocreate'))
%     parpool;
% end

%% Perform initial processing

% process abf and calculate speed threshold
abfStartNumber = 1;
abfEndNumber = length(abf.y);
abfIms = abfStartNumber:abfEndNumber;

% calculate speed threshold
load('speedThreshold')
speed = diff(abf.y);
fastEnough = [false;speed>speedThreshold];

% find y bins within valid range
keepIdx = fastEnough;

% calculate spatial bins
binEdges = 0:binWidth:trackLength;
nBins = trackLength/binWidth;

% get bins: n is the bin number
[~,~,nbin] = histcounts(abf.y(abf.imageIndex(abfIms)),binEdges);
nbin = nbin';

% get run indices

Y = abf.y;
tracklength=1000;
speed=diff(Y);
junction=find(speed<-tracklength*0.2);

endpoints1=[junction' length(Y)]';
startpoints1=[(junction+1)];

startpoints=startpoints1(diff(startpoints1)>1);

startpoints=[startpoints' startpoints1(end)]';

endpoints=endpoints1(diff([1 endpoints1'])>1);

 endpoints=endpoints(2:end);
if length(startpoints)>length(endpoints); 
    startpoints(end)=[];
end

iS=length(startpoints);
iE=length(endpoints);

if iS~=iE;
    iSE=min([iS iE]);
    endpoints=endpoints(1:iSE);
    endpoints=endpoints(1:iSE);
end

runIdx=[startpoints,endpoints];
% remove the first and the last runs if incomplete
if abf.y(runIdx(end,2)) < trackLength-binWidth
    runIdx = runIdx(1:end-1,:);
end
if abf.y(runIdx(1,1)) > binWidth
    runIdx = runIdx(2:end,:);
end
nRuns = size(runIdx,1);

% split runs into odd and even
oddRunsIndices = runIdx(1:2:nRuns,:);
evenRunsIndices = runIdx(2:2:nRuns,:);

%% Generate template

% use odd runs as a template
nCells = size(dfof_sig,2);
tempRunsIndices = oddRunsIndices;
nRunsTemp = size(tempRunsIndices,1);

% set gaussian window
gaussianWindow = gausswin(3*5/binWidth,1);

% loop through cells
dfofMTemp = nan(nRunsTemp,nBins,nCells);

% loop through runs
for r=1:nRunsTemp
    % get current run activity, speed, and bins
    curIndices = tempRunsIndices(r,1):tempRunsIndices(r,2);
    curIndices = curIndices(keepIdx(curIndices));

    % initialize dfof matrices
    dfofCur = nan(nBins,nCells,length(curIndices));
    dfofUse = dfof_sig(curIndices,:)';

    % loop through bins
    for binNumber = 1:nBins
        curBins = nbin(curIndices) == binNumber;
        dfofCur(binNumber,:,curBins) = dfofUse(:,curBins);
    end

    % calculate mean across frames
    dfofMTemp(r,:,:) = mean(dfofCur,3,'omitnan');
end

% perform guassian smoothing
for n = 1:nCells
    for r = 1:nRunsTemp
        dfofMTemp(r,:,n) = gaussianSmoothWithNan(dfofMTemp(r,:,n),gaussianWindow);
    end
end

avgTempGlobal = squeeze(mean(dfofMTemp,1,'omitnan'))';
allNAN = all(isnan(avgTempGlobal),2);
allNANBins = all(isnan(avgTempGlobal),1);
avgTempGlobal(allNAN,:) = zeros(sum(allNAN),nBins);


%% Calculate test dfof

% use even runs to test
testRunIndices = evenRunsIndices;
nRunsTest = size(testRunIndices,1);

% determine keep bins
 removeBins1 = [];
globalBins = find(~ismember(nbin,removeBins1)' & keepIdx);
% % valid template bins to analyze
% useBins =setdiff([1:nBins], removeBins1);

% get all test indices
testIndicesAll = [];
for n=1:nRunsTest
    curIndices = testRunIndices(n,1):testRunIndices(n,2);
    testIndicesAll(end+1:end+length(curIndices)) = curIndices;
end

testUseIndices = intersect(testIndicesAll,globalBins);
nTestIndices = length(testUseIndices);
dfofTestGlobal = dfof_sig(testUseIndices,:)';%row is cell, column is time
testYBins = nbin(testUseIndices);


%% Perform decoding for cell subsets

% valid template bins to analyze
useBins = 1:nBins;

% initialize decdPos
decdPos = struct();
decdPos.avgTemp = avgTempGlobal;
decdPos.dfofTest = dfofTestGlobal;
decdPos.useBins = useBins;
decdPos.testYBins = testYBins;
curCellsAll = zeros(nItr,nSubCell);
decodeYBinsAll = zeros(nItr,nTestIndices);

parfor rr = 1:nItr
    %% Decode position

    % set random stream
   
     workerStream = RandStream('CombRecursive','Seed',2);
   workerStream.State = savedState;
    workerStream.Substream = rr;

    % define cell subsets
    curCells = randsample(workerStream,nCells,nSubCell);
    avgTempCur = avgTempGlobal(curCells,:);
    dfofTestCur = dfofTestGlobal(curCells,:);

    % find pairwise correlation
    c = corr(avgTempCur(:,useBins),dfofTestCur,'rows','pairwise');
    [~,idxMax] = max(c,[],'omitnan');
    decodeYBins = useBins(idxMax);

    % save decoded bins
    curCellsAll(rr,:) = curCells;
    decodeYBinsAll(rr,:) = decodeYBins;
end

decdPos.curCells = curCellsAll;
decdPos.decodeYBins = decodeYBinsAll;
% calculate global error
errorBin = abs(decdPos.decodeYBins - decdPos.testYBins);
decdPos.errorBin = errorBin;
binErrorThresh = 5;
meanError=mean(errorBin,'all','omitnan')*binWidth;% in cm
perCorrect=mean(mean(errorBin<=binErrorThresh,'omitnan'))*100;% or perCorrected=sum(errorBin<=binErrorThresh,'all')/(size(errorBin,1)*size(errorBin,2))*100;
decdPos.binErrorThresh=binErrorThresh;
decdPos.meanError=meanError;
decdPos.perCorrect=perCorrect;

% percentage of correct bins as a function of track location
percorrBinTrack=zeros(nBins,1);
for ibin=1:nBins
    order=find(testYBins==ibin);
    eBin=errorBin(:,order);
    pcb=mean(mean(eBin<=binErrorThresh,'omitnan'))*100;
     percorrBinTrack(ibin)=pcb;
end
decdPos.percorrBinTrack=percorrBinTrack;


%.................apply remove bins after decode processing............
%removeBins = [1:10 191:200 find(allNANBins)]; % only for asynchronous astrocyte activity
removeBins = [1:10 191:200];


remainBinsIdx=find(~ismember(testYBins,removeBins));
testYBinsRemove=testYBins(remainBinsIdx);
decodeYBinsAllRemove=decodeYBinsAll(:,remainBinsIdx);
errorBinRemove=abs(testYBinsRemove - decodeYBinsAllRemove);
meanErrorRemove=mean(errorBinRemove,'all','omitnan')*binWidth;% in cm
perCorrectRemove=mean(mean(errorBinRemove<=binErrorThresh,'omitnan'))*100;% or perCorrected=sum(errorBin<=binErrorThresh,'all')/(size(errorBin,1)*size(errorBin,2))*100;
decdPos.removeBins=removeBins;
decdPos.meanErrorRemove=meanErrorRemove;
decdPos.perCorrectRemove=perCorrectRemove;

%%
% decdPos.decodeYBins(decdPos.decodeYBins==1)=NaN;
% decdPos.decodeYBins(decdPos.decodeYBins==200)=NaN;
% 
% decdPos.testYBins(decdPos.testYBins==1)=NaN;
% decdPos.testYBins(decdPos.testYBins==200)=NaN;
% numeratorTest = errorBin <= binErrorThresh;
% denominatorTest = ~isnan(errorBin);
% VVV=sum(numeratorTest(:)) / sum(denominatorTest(:));
% decdPos.perCorrectRemove=VVV;
%%
% percentage of correct bins as a function of track location
percorrBinTrackRemove=zeros(nBins,1);
for ibin1=1:nBins
    order1=find(testYBinsRemove==ibin1);
    eBin1=errorBinRemove(:,order1);
    pcb1=mean(mean(eBin1<=binErrorThresh,'omitnan'))*100;
     percorrBinTrackRemove(ibin1)=pcb1;
end
decdPos.percorrBinTrackRemove=percorrBinTrackRemove;


% save output
% save('decdPos_dfofSig.mat','decdPos')

% figure,plot(testYBins,'g.','MarkerSize',8)
% hold on
% plot(decodeYBinsAll(10,:),'r.')
% title(['Mean error (cm)=',num2str(meanError),', ',num2str(perCorrect),'% percent was decoded']);
% saveas(gcf,'decdPos_dfofSig.fig');
%  close all
end
