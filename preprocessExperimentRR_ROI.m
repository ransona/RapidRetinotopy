function preprocessExperimentRR_ROI()
expID = inputdlg('Enter expID','Input',[1 50],{'2025-10-15_04_ESPM167'});
av_frames = inputdlg('Enter number of frames averaged','Input',[1 50],{'1'});
acqNumAveragedFrames = str2num(av_frames{1});
resampleFreq = 5;
expID = expID{1};
animalID = expID(15:end);
ylim_fig1 = -0.2;
ylim_fig2 = 0.3;
% copy remote data to local folder
remoteDataDir = fullfile('\\AR-LAB-NAS1\DataServer\Remote_Repository',animalID,expID);
localDataDir = fullfile('V:\Local_Repository',animalID,expID);
disp('Copying data from remote if needed...')

files = dir(fullfile(remoteDataDir, '*.*'));
for k = 1:length(files)
    if ~files(k).isdir
        srcFile = fullfile(remoteDataDir, files(k).name);
        dstFile = fullfile(localDataDir, files(k).name);
        if ~exist(dstFile, 'file')
            disp('Copying data from remote if needed...')
            fprintf('Copying: %s\n', files(k).name);
            copyfile(srcFile, dstFile);
        end
    end
end

% copyfile(fullfile(remoteDataDir,'*.*'),localDataDir);disp('Done');

expRoot = localDataDir;
recordingsRoot = fullfile(expRoot,'rapret');
if ~exist(recordingsRoot)
    mkdir(recordingsRoot);
end

Timeline = load(fullfile(expRoot,[expID,'_Timeline.mat']));
Timeline = Timeline.timelineSession;

%% Process Bonsai stuff
FrameEvents = readtable(fullfile(expRoot,[expID,'_FrameEvents.csv']));
FrameEvents.Properties.VariableNames = {'Frame','Timestamp','Sync','Trial'};
% find BV times when digital flips
flipTimesBV = FrameEvents.Timestamp(find((diff(FrameEvents.Sync))==-1));

% find TL times when digital flips
bvCh = find(ismember(Timeline.chNames,'Bonvision'));
tlDigThresholded = Timeline.daqData(:,bvCh)>2.5;
flipTimesTL = Timeline.time(find((diff(tlDigThresholded))==-1))';

% check NI DAQ caught as many sync pulses as BV produced
pulseDiff = length(flipTimesTL) - length(flipTimesBV);
if pulseDiff > 0
    disp([num2str(pulseDiff),' more pulses in TL']);
    flipTimesTL = flipTimesTL(1:length(flipTimesBV));
elseif pulseDiff < 0
    disp([num2str(pulseDiff*-1),' more pulses in BV']);
    error('Pulse mismatch');
else
    disp('Pulse match');
end

% make model to convert BV time to TL time
% fitlm(input,output); usage flipTimesBVPredicted = predict(mdl1,flipTimesTL);
%mdl1 = fitlm(flipTimesBV,flipTimesTL,'linear');
coeffSlope = flipTimesBV\flipTimesTL;
X = [ones(length(flipTimesBV),1) flipTimesBV];
coeffInter = X\flipTimesTL;
coeffInter = coeffInter(1);
% get trial onset times
% in BV time
trialOnsetTimesBV = [FrameEvents.Timestamp(1);FrameEvents.Timestamp(find(diff(FrameEvents.Trial)==1))];
% in TL time
trialOnsetTimesTL = interp1(flipTimesBV,flipTimesTL,trialOnsetTimesBV,'linear','extrap');
    
% load trial info
allTrials = readtable(fullfile(localDataDir,[expID,'_all_trials.csv']));
allTrials(:, 'stim') = [];
allTrials(:, 'duration') = [];
allTrials(:, 'F1_type') = [];
paramNames = allTrials.Properties.VariableNames;
allTrials = table2array(allTrials(:, vartype('numeric'))); % ignoring multiple features within each trial


% add timestamps
allTrials = [trialOnsetTimesTL,allTrials];
% add starttime as parameter
paramNames = ['starttime',paramNames];

% add running trace
Encoder = readtable(fullfile(expRoot,[expID,'_Encoder.csv']));
Encoder.Properties.VariableNames = {'Frame','Timestamp','Trial','Position'};
wheelPos = Encoder.Position;
wheelTimestamps = interp1(flipTimesBV,flipTimesTL,Encoder.Timestamp,'linear','extrap');
% wheelTimestamps = predict(mdl1,Encoder.Timestamp);
% resample wheel to linear timescale
wheelLinearTimescale = wheelTimestamps(1):0.01:wheelTimestamps(end);
wheelPos2 = conv(interp1(wheelTimestamps,wheelPos,wheelLinearTimescale),ones([1,50])/50,'same');
%wheelPos2 = smooth(interp1(wheelTimestamps,wheelPos,wheelLinearTimescale),50);
wheelSpeed = (([0;diff(wheelPos2')]*-1)*(62/1024))*100;

% save data
bvDataRoot = fullfile(expRoot,'bonsai');
if ~exist(bvDataRoot)
    mkdir(bvDataRoot);
end

%% process ca2+ imaging traces
tifName = dir(fullfile(localDataDir,'*.tif'));
tifName1 = tifName.name;
t = Tiff(fullfile(localDataDir,tifName1),'r');

resp = questdlg('Select ROI?');
if strcmp(resp,'Yes')
    roiFrames = [];
    for iFrame = 1:20
        roiFrames(iFrame,:,:) = read(t);
    end
    mean_frame = squeeze(mean(roiFrames,1));
    figure;
    imagesc(mean_frame);
    title('Select a Rectangular ROI');

    % select an ROI
    roi = drawrectangle;

    % Get the position of the selected rectangle
    roiPosition = round(roi.Position); % [x, y, width, height]

    % Extract ROI data
    x = roiPosition(1);
    y = roiPosition(2);
    w = roiPosition(3);
    h = roiPosition(4);
    t.close;
    if (x + w)>size(roiFrames,2)
        w = size(roiFrames,2) - x - 1;
    end
    if (y + h)>size(roiFrames,3)
        h = size(roiFrames,3) - y -1;
    end    
else
    roiFrames = read(t);
    x = 1;
    y = 1;
    w = size(roiFrames,2)-1;
    h = size(roiFrames,1)-1;
    t.close;
end

% tifName = dir(fullfile(localDataDir,'*.tif'));
% t = Tiff(fullfile(localDataDir,tifName),'r');
% 
% imageData = [];
% tic
% frameTrace = [];
% while true
%     frame = read(t);
%     frame = frame(y:y+h,x:x+w);
%     frame = mean(frame,[1,2]);
%     frameTrace(end+1)=frame;
%     if t.lastDirectory()
%         break
%     end
%     t.nextDirectory()
% end
% t.close;

% cycle through tifs averaging frames (or roi) of each and accumulate all
tifList = dir(fullfile(localDataDir, '*.tif'));
frameTrace = [];

for i = 1:length(tifList)
    tifPath = fullfile(localDataDir, tifList(i).name);
    t = Tiff(tifPath, 'r');
    fprintf('Reading TIFF %d of %d: %s\n', i, length(tifList), tifList(i).name);

    while true
        frame = read(t);
        frame = frame(y:y+h, x:x+w);        % crop region
        frame = mean(frame, [1, 2]);        % average over x,y
        frameTrace(end+1) = frame;          % append to overall trace

        if t.lastDirectory()
            break;
        end
        t.nextDirectory();
    end

    t.close();
end



% make mean trace of frame
frameTrace(1:3) = median(frameTrace);
smoothLength = floor(length(frameTrace)/20);
frameTrace = (frameTrace - min(conv(frameTrace,ones([1,smoothLength])/smoothLength,'valid')))/min(conv(frameTrace,ones([1,smoothLength])/smoothLength,'valid'));

% determine which channel has frame timing pulses
neuralFramesIdx  = find(ismember(Timeline.chNames,'MicroscopeFrames'));
neuralFramesPulses = Timeline.daqData(:,neuralFramesIdx)>1;
% divide the frame counter by the number of depths & averaging factor.
%Timeline.rawDAQData(:,neuralFramesIdx)=ceil(Timeline.rawDAQData(:,neuralFramesIdx)/depthCount/acqNumAveragedFrames);

% determine time of each frame
frameTimes = Timeline.time(diff(neuralFramesPulses)==1);
frameTimes = frameTimes(1:acqNumAveragedFrames:length(frameTimes));

frameRate = 1/median(diff(frameTimes));

minSamples = min([length(frameTimes),length(frameTrace)]);

frameTimes = frameTimes(1:minSamples);
frameTrace = frameTrace(1:minSamples);

% determine timeline times when we want the Ca signal of each cell
% +1 and -1 are because we want to make sure we only include frame
% times which are available at all depths
outputTimes = frameTimes(1)+1:1/resampleFreq:frameTimes(end)-1;
alldF = interp1(frameTimes,frameTrace,outputTimes);
disp('Saving 2-photon data...');

% save for matlab
s2pData.alldF = alldF;
s2pData.t = outputTimes;
save(fullfile(recordingsRoot,'s2pData.mat'),'s2pData');

trialDat.trialProperties =  allTrials;
trialDat.paramNames = paramNames;
save(fullfile(recordingsRoot,'trialDat.mat'),'s2pData');

% cycle through stim conditions collecting average trace of each
allMeanResp = [];
allMeanAmp = [];
uniqueCond = unique(allTrials(:,2:end),'rows');
% add empty column for removed onset column
uniqueCond = [nan([size(uniqueCond,1),1]),uniqueCond];
% find which is x and y params
x_column = find(strcmp(paramNames, 'F1_x'));
y_column = find(strcmp(paramNames, 'F1_y'));
max_mean_y = 0;
for iCond = 1:size(uniqueCond,1)
    validTrials = find(allTrials(:,x_column)==uniqueCond(iCond,x_column) & allTrials(:,y_column)==uniqueCond(iCond,y_column));
    allResp{iCond} = [];
    for iTrial = 1:length(validTrials)
        trialOnsetTime = allTrials(validTrials(iTrial),1);
        trialOnsetFrameSample = find(outputTimes>=trialOnsetTime,1);
        allResp{iCond} = [allResp{iCond};alldF(trialOnsetFrameSample-5:trialOnsetFrameSample+8)];
        allResp{iCond}(end,:)=allResp{iCond}(end,:)-allResp{iCond}(end,5);
    end
    allMeanResp(iCond,:)=median(allResp{iCond},1);
    allMeanRespErr(iCond,:)=std(allResp{iCond},1)/sqrt(size(allResp{iCond},1)-1);
    allMeanAmp(iCond,:)=median(allMeanResp(iCond,:),2);
end
disp('All done');
figure;
plotsize = ceil(sqrt(size(uniqueCond,1)));
ax = [];
tVector = linspace(-1,2,length(allMeanResp(1,:)));
[dummy idx] = sort(uniqueCond(:,y_column));
y_limit = [min(allMeanResp(:)),max(allMeanResp(:))];
for iCond = 1:size(uniqueCond,1)
    ax(end+1)=subplot(3,7,iCond);
    hold on;
    plot(tVector,allResp{idx(iCond)}','Color',[.9 .9 .9]);
    plot(tVector,allMeanResp(idx(iCond),:),'LineWidth',2);
    errorbar(tVector,allMeanResp(idx(iCond),:),allMeanRespErr(idx(iCond),:));
    ylim([y_limit(1)-0.2,y_limit(2)+0.2]);
    title(['x=',num2str(uniqueCond(idx(iCond),x_column)),',y=',num2str(uniqueCond(idx(iCond),y_column))]);
end
linkaxes(ax)

end

function frameMean = loadSuite2PVideoMeanFrame(pathToBinary,frameSize)

% fclose all
% pathToBinary = 'D:\ACC Data\2016-05-28_02_CFEB014\suite2p\plane0\data.bin';
% frameSize = [256 256];
blockSize = 1000;

finfo = dir(pathToBinary);
fsize = finfo.bytes;
fid = fopen(pathToBinary);
frameCountCalculation = fsize/frameSize(1)/frameSize(2)/2;

framesInSet = int16([256,256,frameCountCalculation]);

for iStart = 1:blockSize:frameCountCalculation
    disp(['Frame ',num2str(iStart),' of ',num2str(frameCountCalculation)]);
    lastFrame = iStart + blockSize-1;
    lastFrame = min(lastFrame,frameCountCalculation);
    framesToRead = lastFrame - iStart + 1;
    framesInSet(1:frameSize(1),1:frameSize(2),iStart:lastFrame) = reshape(fread(fid,frameSize(1)*frameSize(2)*framesToRead,'int16'),[frameSize(1),frameSize(2),framesToRead]);
end

framesInSet = mean(framesInSet,1);
framesInSet = mean(framesInSet,2);
frameMean = squeeze(framesInSet);

fclose(fid);

end