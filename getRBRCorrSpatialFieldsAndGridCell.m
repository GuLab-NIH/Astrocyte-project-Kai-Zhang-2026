% This code is used to get run-by-run activity and consistency, spatial fields and grid cells

% load data from each imaging session to generate neuronal population activity and speed

% load data
d=dir('dfof*.mat');
for n=1:length(d);
    load(d(n).name);
end
load('abfFake.mat');

% regress out speed first, linear
speed=[0;diff(abfFake.y)];
calciumAct=zeros(size(dfof_sig));
for nCell=1:size(dfof_sig,2)
    eachCell=dfof_sig(:,nCell);
     mdl = fitlm(speed,eachCell);
    eachCell1 = mdl.Residuals.Raw;
    calciumAct(:,nCell)=eachCell1;
end
dfof_sig=calciumAct;


N=size(dfof,2);%N is the number of cells that needs to get dfof
%load parameters for the slice fit
nCellStart=1;
nCellEnd=N;
imageStartNumber=1;
imageEndNumber=length(abfFake.t);
abfStartNumber=imageStartNumber;
abfEndNumber=imageEndNumber;


load('speedThreshold.mat')
binWidth=5;
trackStart=0;
trackEnd=1000;


Pvalue1=0.8;
Pvalue2=0.8;
Pvalue3=0.25;
abf=abfFake;

clear dfofM_sig
%get run by run actvity
mkdir('RunByRun_sig');
cd('RunByRun_sig')
[dfofM_sig]=getRunByRunActivity(nCellStart,nCellEnd,imageStartNumber,imageEndNumber,abfStartNumber,abfEndNumber,binWidth,trackStart,trackEnd,speedThreshold,dfof_sig,abfFake);
save('dfofM_sig.mat','dfofM_sig');

r=[];%generally now many R,how many C
c=[];
%find a general size of dfofM_sig
if length(dfofM_sig)>=5;
    for n=1:5;
        if ~isempty(dfofM_sig{n});
            r=size(dfofM_sig{n},1);
            c=size(dfofM_sig{n},2);
        end
     end
else
    for n=1:length(dfofM_sig);
        if ~isempty(dfofM_sig{n});
            r=size(dfofM_sig{n},1);
            c=size(dfofM_sig{n},2);
        end
    end
end

dfofMInterpM_sig={};%remove first and last runs, and interpolate non nan values
for n=1:length(dfofM_sig);
    dfofMInterpM_sig{n}=[];
    thisdfofM=dfofM_sig{n};
    if isempty(thisdfofM);
        dfofMInterpM_sig{n}=NaN(r-2,c);
    else
        for m=2:size(thisdfofM,1)-1;
            if length(find(~isnan(thisdfofM(m,:))))>1;%at least two numbers are not nan
             dfofMInterpM_sig{n}(m-1,:)=naninterp(thisdfofM(m,:));
               %if there are less than 2 non-nan numbers, keep nan
            else
              dfofMInterpM_sig{n}(m-1,:)=thisdfofM(m,:);  
            end
        end
      end
end

save('dfofMInterpM_sig.mat','dfofMInterpM_sig');

cd ../
%% 1. classify grid cells and get spatial fields
mkdir('PValueClassifier_KY2_6_sig');
clear params
clear grid
clear nongrid
clear allCells
clear useRunNumbers
clear answerAll

disp('calculating dfofaveragesmooth, dfofaveragesmoothFields, and running grid cell classifier');

useRunNumbers=1:1:size(dfofM_sig{1},1);
%put all these numbers in a struct for future saving
for n=1:N;
params{n}.useRunNumbers=useRunNumbers;
params{n}.nCellStart=nCellStart;
params{n}.nCellEnd=nCellEnd;
params{n}.imageStartNumber=imageStartNumber;
params{n}.imageEndNumber=imageEndNumber;
params{n}.abfStartNumber=abfStartNumber;
params{n}.abfEndNumber=abfEndNumber;
params{n}.trackStart=trackStart;
params{n}.trackEnd=trackEnd;
params{n}.binWidth=binWidth;
params{n}.speedThreshold=speedThreshold;
params{n}.Pvalue1=Pvalue1;
params{n}.Pvalue2=Pvalue2;
params{n}.Pvalue3=Pvalue3;
end

%create database for all grid cells
grid.dfofUse=[];
grid.dfofaveragesmooth=[];
grid.dfofaveragesmoothFields=[];
grid.Pvalues=[];
grid.inFieldBins={};
grid.outFieldBins={};
grid.transitions=[];
grid.percentageBins=[];
grid.fieldStartEnds={};
grid.fieldCenters={};
grid.fieldSpacings={};
grid.fieldWidths={};
grid.meanInField=[];
grid.meanOutField=[];
grid.ratioInOut=[];
grid.minSpacing=[];
grid.maxWidth=[];
grid.indices=[];

mkdir('PValueClassifier_KY2_6_sig\grid');

%create database for all non grid cells
nongrid.dfofUse=[];
nongrid.dfofaveragesmooth=[];
nongrid.dfofaveragesmoothFields=[];
nongrid.Pvalues=[];
nongrid.inFieldBins={};
nongrid.outFieldBins={};
nongrid.transitions=[];
nongrid.percentageBins=[];
nongrid.fieldStartEnds={};
nongrid.fieldCenters={};
nongrid.fieldSpacings={};
nongrid.fieldWidths={};
nongrid.meanInField=[];
nongrid.meanOutField=[];
nongrid.ratioInOut=[];
nongrid.minSpacing=[];
nongrid.maxWidth=[];
nongrid.indices=[];

mkdir('PValueClassifier_KY2_6_sig\nongrid');

%the line below is to save the output of the results for resons of why a
%cell is not a grid cell
diary PValueClassifier_KY2_6_sig\output.out

  for n=nCellStart:nCellEnd;
    n
    [answer,fields]=isGridCellKYModified2_includeSig(n,imageStartNumber,imageEndNumber,abfStartNumber,abfEndNumber,trackStart,trackEnd,binWidth,speedThreshold,Pvalue1,Pvalue2,Pvalue3,dfof_sig,dfof_sig,abf);
    answerAll((n-nCellStart+1),1)=answer;
    
    %save the figure
    filename1 = sprintf('%s_%d.fig', 'cell', n);
    filename2 = sprintf('%s_%d.tif', 'cell', n);
    
    %if one cell is a grid cell, put this cell to the grid cell database
    if answerAll((n-nCellStart+1),1)==1;
        grid.dfofUse(:,end+1)=fields.dfofUse;
        grid.dfofaveragesmooth(:,end+1)=fields.dfofaveragesmooth;
        grid.dfofaveragesmoothFields(:,end+1)=fields.dfofaveragesmoothFields;
        grid.Pvalues(:,end+1)=fields.Pvalues;
        grid.inFieldBins{end+1}=fields.inFieldBins;
        grid.outFieldBins{end+1}=fields.outFieldBins;
        grid.transitions(:,end+1)=fields.transitions;
        grid.percentageBins(:,end+1)=fields.percentageBins;
        grid.fieldStartEnds{end+1}=fields.fieldStartEnds;
        grid.fieldCenters{end+1}=fields.fieldCenters;
        grid.fieldSpacings{end+1}=fields.fieldSpacings;
        grid.fieldWidths{end+1}=fields.fieldWidths;
        grid.meanInField(:,end+1)=fields.meanInField;
        grid.meanOutField(:,end+1)=fields.meanOutField;
        grid.ratioInOut(:,end+1)=fields.ratioInOut;
        grid.minSpacing(:,end+1)=min(fields.fieldSpacings);
        grid.maxWidth(:,end+1)=max(fields.fieldWidths);
        
        %save it to "grid" folder
        savedir ='PValueClassifier_KY2_6_sig\grid';
        saveas(gcf,fullfile(savedir,filename1));
        saveas(gcf,fullfile(savedir,filename2));
        
        %if one cell is a non-grid cell, put this cell to the non-grid cell
        %database
    else
        nongrid.dfofUse(:,end+1)=fields.dfofUse;
        nongrid.dfofaveragesmooth(:,end+1)=fields.dfofaveragesmooth;
        nongrid.dfofaveragesmoothFields(:,end+1)=fields.dfofaveragesmoothFields;
        nongrid.Pvalues(:,end+1)=fields.Pvalues;
        nongrid.inFieldBins{end+1}=fields.inFieldBins;
        nongrid.outFieldBins{end+1}=fields.outFieldBins;
        nongrid.transitions(:,end+1)=fields.transitions;
        nongrid.percentageBins(:,end+1)=fields.percentageBins;
        nongrid.fieldStartEnds{end+1}=fields.fieldStartEnds;
        nongrid.fieldCenters{end+1}=fields.fieldCenters;
        nongrid.fieldSpacings{end+1}=fields.fieldSpacings;
        nongrid.fieldWidths{end+1}=fields.fieldWidths;
        nongrid.meanInField(:,end+1)=fields.meanInField;
        nongrid.meanOutField(:,end+1)=fields.meanOutField;
        nongrid.ratioInOut(:,end+1)=fields.ratioInOut;
        nongrid.minSpacing(:,end+1)=min(fields.fieldSpacings);
        nongrid.maxWidth(:,end+1)=max(fields.fieldWidths);
        
        %save it to "nongrid" folder
        savedir ='PValueClassifier_KY2_6_sig\nongrid';
        saveas(gcf,fullfile(savedir,filename1));
        saveas(gcf,fullfile(savedir,filename2));
    end
    
end

%stop saving command
diary off

%find indices for grid and non grid cells
grid.indices=find(answerAll);
nongrid.indices=find(1-answerAll);

%save results:
save('PValueClassifier_KY2_6_sig\grid.mat','grid'); %grid cells !!!!
save('PValueClassifier_KY2_6_sig\nongrid.mat','nongrid');
save('PValueClassifier_KY2_6_sig\params.mat','params');

%save all cells in one file according to their indices.
allCells.dfofUse=[];
allCells.dfofaveragesmooth=[];
allCells.dfofaveragesmoothFields=[];
allCells.Pvalues=[];
allCells.inFieldBins={};% spatial fields !!!!
allCells.outFieldBins={};
allCells.transitions=[];
allCells.percentageBins=[];
allCells.fieldStartEnds={};
allCells.fieldCenters={};
allCells.fieldSpacings={};
allCells.fieldWidths={};
allCells.meanInField=[];
allCells.meanOutField=[];
allCells.ratioInOut=[];
allCells.minSpacing=[];
allCells.maxWidth=[];
allCells.indices=[];

for n=1:length(grid.indices);
    allCells.dfofUse(:,grid.indices(n,1))=grid.dfofUse(:,n);
    allCells.dfofaveragesmooth(:,grid.indices(n,1))=grid.dfofaveragesmooth(:,n);
    allCells.dfofaveragesmoothFields(:,grid.indices(n,1))=grid.dfofaveragesmoothFields(:,n);
    allCells.Pvalues(:,grid.indices(n,1))=grid.Pvalues(:,n);
    allCells.inFieldBins{grid.indices(n,1)}=grid.inFieldBins{n};
    allCells.outFieldBins{grid.indices(n,1)}=grid.outFieldBins{n};
    allCells.transitions(1,grid.indices(n,1))=grid.transitions(1,n);
    allCells.percentageBins(1,grid.indices(n,1))=grid.percentageBins(1,n);
    allCells.fieldStartEnds{grid.indices(n,1)}=grid.fieldStartEnds{n};
    allCells.fieldCenters{grid.indices(n,1)}=grid.fieldCenters{n};
    allCells.fieldSpacings{grid.indices(n,1)}=grid.fieldSpacings{n};
    allCells.fieldWidths{grid.indices(n,1)}=grid.fieldWidths{n};
    allCells.meanInField(1,grid.indices(n,1))=grid.meanInField(1,n);
    allCells.meanOutField(1,grid.indices(n,1))=grid.meanOutField(1,n);
    allCells.ratioInOut(1,grid.indices(n,1))=grid.ratioInOut(1,n);
    allCells.minSpacing(1,grid.indices(n,1))=grid.minSpacing(1,n);
    allCells.maxWidth(1,grid.indices(n,1))=grid.maxWidth(1,n);
    allCells.indices(grid.indices(n,1),1)=grid.indices(n,1);
end

for n=1:length(nongrid.indices);
    allCells.dfofUse(:,nongrid.indices(n,1))=nongrid.dfofUse(:,n);
    allCells.dfofaveragesmooth(:,nongrid.indices(n,1))=nongrid.dfofaveragesmooth(:,n);
    allCells.dfofaveragesmoothFields(:,nongrid.indices(n,1))=nongrid.dfofaveragesmoothFields(:,n);
    allCells.Pvalues(:,nongrid.indices(n,1))=nongrid.Pvalues(:,n);
    allCells.inFieldBins{nongrid.indices(n,1)}=nongrid.inFieldBins{n};
    allCells.outFieldBins{nongrid.indices(n,1)}=nongrid.outFieldBins{n};
    allCells.transitions(1,nongrid.indices(n,1))=nongrid.transitions(1,n);
    allCells.percentageBins(1,nongrid.indices(n,1))=nongrid.percentageBins(1,n);
    allCells.fieldStartEnds{nongrid.indices(n,1)}=nongrid.fieldStartEnds{n};
    allCells.fieldCenters{nongrid.indices(n,1)}=nongrid.fieldCenters{n};
    allCells.fieldSpacings{nongrid.indices(n,1)}=nongrid.fieldSpacings{n};
    allCells.fieldWidths{nongrid.indices(n,1)}=nongrid.fieldWidths{n};
    allCells.meanInField(1,nongrid.indices(n,1))=nongrid.meanInField(1,n);
    allCells.meanOutField(1,nongrid.indices(n,1))=nongrid.meanOutField(1,n);
    allCells.ratioInOut(1,nongrid.indices(n,1))=nongrid.ratioInOut(1,n);
    allCells.minSpacing(1,nongrid.indices(n,1))=nongrid.minSpacing(1,n);
    allCells.maxWidth(1,nongrid.indices(n,1))=nongrid.maxWidth(1,n);
    allCells.indices(nongrid.indices(n,1),1)=nongrid.indices(n,1);
end

%save results:
save('PValueClassifier_KY2_6_sig\allCells.mat','allCells'); 

% fix grid fields
clear allCellsCorrected
cd('PValueClassifier_KY2_6_sig');
plotstuff=1;
trackLength=trackEnd-trackStart;
[allCellsCorrected]=correctPValue(allCells,grid,nongrid,params,binWidth,trackLength,dfof_sig,abf,plotstuff);

cd ../
%% 2. calculate run-by-run consistency

% load data
name='dfofaveragesmooth_*';
fn= dir(name);
for n=1:length(fn);
load(fn(n).name);
end

disp('interp averaged activity')
%generate interpolated dfofaveragesmooth and dfofaveragesmooth_sig
dfofaveragesmooth_interp=[];
dfofaveragesmooth_sig_interp=[];

for n=1:size(dfofaveragesmooth,2);
    disp(n)
    A=dfofaveragesmooth(:,n);
    if length(find(~isnan(A)))>1;%at least two numbers are not nan
        dfofaveragesmooth_interp(:,n)=naninterp(A);
    else
        A(isnan(A))=0;
        dfofaveragesmooth_interp(:,n)=A;
    end
    
    A=dfofaveragesmooth_sig(:,n);
    if length(find(~isnan(A)))>1;%at least two numbers are not nan
        dfofaveragesmooth_sig_interp(:,n)=naninterp(A);
    else
        %if there are less than 2 non-nan numbers, keep nan
        dfofaveragesmooth_sig_interp(:,n)=A;
    end 
        
end


disp('correlation RunByRun sig')
cd('RunByRun_sig');  
load('dfofM_sig.mat');
load('dfofMInterpM_sig.mat')

corrInfo=[];
%first compute the correlation of each run to the mean dfofaveragesmooth

corrInfo.noNaN=[];%indicate runs with no nans. If a run has no nan, it will be 1, if it has nan, it will be 0.
for n=1:length(dfofMInterpM_sig);
    for m=1:size(dfofMInterpM_sig{n},1);
        if ~isempty(find(isnan(dfofMInterpM_sig{n}(m,:))));
            corrInfo.noNaN(m,n)=0;
        else
            corrInfo.noNaN(m,n)=1;
        end
    end
end

%first compute the correlation of each run to the mean dfofaveragesmooth
corrInfo.toMean=[];%first compute the correlation of each run to the mean dfofaveragesmooth
corrInfo.meantoMean=[]; %mean of to mean
for n=1:length(dfofMInterpM_sig);
    for m=1:size(dfofMInterpM_sig{n},1);
        if corrInfo.noNaN(m,n)==1
            corrInfo.toMean(m,n)=corr(dfofMInterpM_sig{n}(m,:)',dfofaveragesmooth_sig_interp(:,n));
        else
           corrInfo.toMean(m,n)=NaN; 
        end
    end
    A=corrInfo.toMean(:,n);
    corrInfo.meantoMean(1,n)=mean(A(~isnan(A)));
end

%second compute the adjescent run correlation
corrInfo.toNext=[];
corrInfo.meantoNext=[];
for n=1:length(dfofMInterpM_sig);
    for m=1:size(dfofMInterpM_sig{n},1)-1;
        A=dfofMInterpM_sig{n}(m,:);
        B=dfofMInterpM_sig{n}(m+1,:);
        if corrInfo.noNaN(m,n)*corrInfo.noNaN(m+1,n)==1;
            corrInfo.toNext(m,n)=corr(A',B');
        else
            corrInfo.toNext(m,n)=NaN;
        end
    end
      C=corrInfo.toNext(:,n);     
 corrInfo.meantoNext(1,n)=mean(C(~isnan(C)));
end

%3rd compute the corr of this run and all the others after it
corrInfo.toOthers=[];
corrInfo.meantoOthers=[];
for n=1:length(dfofMInterpM_sig);
    H=[];
    for m=1:size(dfofMInterpM_sig{n},1)-1;
        for i=m+1:size(dfofMInterpM_sig{n},1);
             A=dfofMInterpM_sig{n}(m,:);
             B=dfofMInterpM_sig{n}(i,:);
        if corrInfo.noNaN(m,n)*corrInfo.noNaN(i,n)==1;
            H(end+1,1)=corr(A',B');
        else
        H(end+1,1)=NaN;
        end
        end
    end
    corrInfo.toOthers(:,n)=H;
    corrInfo.meantoOthers(1,n)=mean(H(~isnan(H)));
end

save('corrInfoSpeedOut.mat','corrInfo');
close all

cd ../

