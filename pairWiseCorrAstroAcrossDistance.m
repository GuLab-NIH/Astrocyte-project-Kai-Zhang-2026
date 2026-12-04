
 % method to get pairwise correlation and  anatomical distance for each
 % imaging sessions

% load data from each imaging session
load('abfFake.mat')   
name='dfof_sig*';
 F=dir(name);
load(F(1).name); 
dfof_sig=dfof_sig(speed>speedThreshold,:);
%1, pairwise correlation
C = corr(dfof_sig);             
upperVals = C(triu(true(size(C)),1));   
sync_mean = nanmean(upperVals);

%2, pairwise correlation of shuffle
  upperVals11=[];
for nshuffle=1:1000
    Xshuf = zeros(size(dfof_sig));          
    for i = 1:size(dfof_sig,2)
        Xshuf(:,i) = dfof_sig(randperm(size(dfof_sig,1)),i);
    end      
    Rshuf = corr(Xshuf);
    shufCorr = Rshuf(triu(true(size(Rshuf)),1));  
   upperVals11=[upperVals11,shufCorr];
end
upperVals11=nanmean(upperVals11,2);

%   anatomical distance
load('allROIs.mat')% astrocyte
roi=roi(:,:,roiIdxUse);

load('allROIs_512.mat') % neuron
roi=roi_512;

anaDis=[];
for i=1:size(roi,3)
    A=squeeze(roi(:,:,i));
    [row_indices, col_indices, values] = find(A);

    % Calculate the total mass (sum of the non-zero elements)
    totalMass = sum(values);
    
    % Calculate the center of mass in the x (columns) and y (rows) directions
    x_center = sum(col_indices .* values) / totalMass;
    y_center =sum(row_indices .* values) / totalMass;
    coord=[x_center,y_center];
    anaDis=[anaDis;coord];
end
anaDisPair=pdist(anaDis);


%% plot
 % load results of pairwise correlation and anotomical distance from all imaging sessions

% load('mice_sync_mean.mat')% pairwise correlation
% load('mice_sync_meanShuffle.mat')% shuffled pairwise correlation

%load('mice_anaDisPair.mat')% anatomical distance
mice_anaDis_corrPairAll1=[];
mice_anaDis_corrPairAll=[];
edges = 0:20:720;  % size: 512*512, bin width: 20 pixels ~=20um

for ii=1:length(mice_anaDisPair)
    eachMouseAA=mice_anaDisPair{ii};
    eachMouseNN1=mice_sync_mean{ii};
    eachMouseNN=mice_sync_meanShuffle{ii};

   for jj=1:length(eachMouseAA)

            R1=eachMouseNN1{jj};
            R=eachMouseNN{jj};
            D1=eachMouseAA{jj};
             anaDis_corrPair1=cell(1,length(edges)-1);
             anaDis_corrPair=cell(1,length(edges)-1);

            for nBins=1:length(D1) % for each anatomical distance
                for nedges=1:length(edges)-1 % loop distance bins
                    if D1(nBins)>edges(nedges) && D1(nBins)<=edges(nedges+1)
                        anaDis_corrPair1{nedges}=[anaDis_corrPair1{nedges};R1(nBins)];      

                        anaDis_corrPair{nedges}=[anaDis_corrPair{nedges};R(nBins)];      
                    end
                end
            end
         mice_anaDis_corrPairAll1=[mice_anaDis_corrPairAll1;anaDis_corrPair1];
         mice_anaDis_corrPairAll=[mice_anaDis_corrPairAll;anaDis_corrPair];

   end
end
M1= cellfun(@(x) mean(x,'omitnan'), mice_anaDis_corrPairAll1);% real
M = cellfun(@(x) mean(x,'omitnan'), mice_anaDis_corrPairAll);% shuffle
meanValue1=nanmean(M1,1);
semValue1=nansem(M1,1);

meanValue=nanmean(M,1);
semValue=nansem(M,1);

NN=25;
vv=[1:length(meanValue1(1:NN))]';
[r,p]=corr(vv,meanValue1(1:NN)',"rows","complete");

[p3,~,~,effectSize]=anovaRM2W_full_BH(M1(:,1:NN)',M(:,1:NN)');
p3=p3(1);

figure,hold on
errorbar(meanValue1(1:NN),semValue1(1:NN))
errorbar(meanValue(1:NN),semValue(1:NN))
ylabel('Correlation')
xlabel('Anatomical distance (pixels), bin width=20')
title(['p(anova)=', num2str(p3), '; p(corr)=', num2str(p), '; r=', num2str(r)])
