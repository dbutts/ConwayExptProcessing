
%function data = simpleAlignment
%%
% 3/2026 mjg -- wrote it
% 7/2026 mjg -- major refactoring

%% Set paths
setPathsAndFlags;
addpath(genpath(fullfile(codedir, 'ConwayExptProcessing')))


if ~exist('t_offset_sec', 'var')
    t_offset_sec = 0;
end

fprintf('Time offset from previous plexon files = %f\n', t_offset_sec);

% t_offset_sec = input('Total time of previous plexon recordings: ');
% if isempty(t_offset)
%     t_offset_sec = 0;
% end
%% Initialization for everyone given setup

pl2 = PL2ReadFileIndex(plexon_fname);
[events.count, events.timeStamps, events.strobeNumber] = plx_event_ts(plexon_fname, 257);
%% Hardcoded values
plexonAnalogScale = 1e-3;
LumScale = 0.1085;
minFixationDuration = 0.6;
maxFixationErrorPix = 45;
minSpikes = 2000;
ETdist_thresh=40;
nLags = 10;
upSampleFactor = 1;
onlineSortingOnly = false;
%% Load kofiko data
g_strcts = loadKofikoStructs(mainKofiko_fname);
trial = loadKofikoTrialData(kofiko_subfolder,mainKofiko_fname,filenameP);
monkey_name = g_strcts.g_strctAppConfig.m_strctSubject.m_strName;
%% %%%%%%%% Time alignment %%%%%%%%%%
tic;
fprintf('Loading Kofiko eye signals and converting to plexon time\n')
B = KofikoPlexonStrobesLinReg(g_strcts, plexon_fname);
% numDigitsInLastSpkChan = ceil(log10(length(pl2.SpikeChannels)));
% fs = pl2.SpikeChannels{1}.SamplesPerSecond;
% [adfreq,n,ts,fn,ad] = plx_ad_v('/home/bizon/Data/V1_Fovea/Sprout/261211/261211_165137_Sprout.pl2', ['SPKC' num2str(1, ['%0' num2str(numDigitsInLastSpkChan) '.f'])]);
% B(1) = B(1) + n/fs;

%B(1) = B(1) + t_offset_sec;

t_offset_sec
%% Plexon eye data

% make vector of plexon sample times, starting at 0
temp = vertcat(pl2.AnalogChannels{:});
analogChanNames = {temp.Name};
numDigitsInLastAIchan = ceil(log10(sum(cellfun(@(x) ~isempty(x),...
    regexp(analogChanNames, 'AI')))));
chanName =  ['AI' num2str(1, ['%0' num2str(numDigitsInLastAIchan) '.f'])];
[adfreq, n, ~, ~, ~] = plx_ad_v(plexon_fname, chanName);
t_plexon = (0:n-1)/adfreq;

[Kofiko_ET_TS, Kofiko_Xpix,...
    Kofiko_Ypix, KofikoGains,...
    KofikoOffsets, KofikoGains_Plexon,...
    KofikoOffsets_Plexon]...
    = loadKofikoEyeData(g_strcts,t_plexon, B);

Kofiko_ET_TS_PlexonTime = [ones(size(Kofiko_ET_TS)) Kofiko_ET_TS]*B;

chanNums = 1:8;
PlexET_times = t_plexon;
PlexET_ad_calib = loadPlexonEyeData(plexon_fname, chanNums, rig, plexonAnalogScale, KofikoGains_Plexon);

%% %%%%%%%%%%%%%% Trial analysis %%%%%%%%%%%%%%
% Determine stimulus intervals
stimTiming = getStimTiming(trial, B);

%% %%%%%%%%%%%%% Load and organize spike data %%%%%%%%%%%%%
% if using kilosort

spkData = organizeSpikeDataByTrial(stimTiming.stimIntervals,plexon_fname, minSpikes, ks_path, onlineSortingOnly, t_offset_sec);

%% %%%%%%%%%%%%% Extract fixinfo %%%%%%%%%%%%%

ETdata = extractFixInfo(trial, stimTiming);

%% Bin Kofiko eye signal timestamps by stimulus intervals (i.e., by trial)

KofikoET_cellArrays.Kofiko_ET_TS_PlexonTime_cellArray = binByStimIntervals(Kofiko_ET_TS_PlexonTime,  Kofiko_ET_TS_PlexonTime, stimTiming.stimIntervals);
KofikoET_cellArrays.Kofiko_Xpix_cellArray = binByStimIntervals(Kofiko_ET_TS_PlexonTime,  Kofiko_Xpix, stimTiming.stimIntervals);
KofikoET_cellArrays.Kofiko_Ypix_cellArray = binByStimIntervals(Kofiko_ET_TS_PlexonTime, Kofiko_Ypix, stimTiming.stimIntervals);

%% Bin Plexon eye signal by stimulus intervals

PlexET_cellArrays.t_plexon_cellArray = binByStimIntervals(t_plexon, t_plexon, stimTiming.stimIntervals);

% pupils
PlexET_cellArrays.pupil1_plexon_cellArray = binByStimIntervals(t_plexon, PlexET_ad_calib(:,3), stimTiming.stimIntervals);
PlexET_cellArrays.pupil2_plexon_cellArray = binByStimIntervals(t_plexon, PlexET_ad_calib(:,4), stimTiming.stimIntervals);
% formerly "right eye"
PlexET_cellArrays.eyeX2_plexon_calib_cellArray = binByStimIntervals(t_plexon, PlexET_ad_calib(:,5), stimTiming.stimIntervals);
PlexET_cellArrays.eyeY2_plexon_calib_cellArray = binByStimIntervals(t_plexon, PlexET_ad_calib(:,6), stimTiming.stimIntervals);
% formerly "left eye"
PlexET_cellArrays.eyeX1_plexon_calib_cellArray = binByStimIntervals(t_plexon, PlexET_ad_calib(:,7), stimTiming.stimIntervals);
PlexET_cellArrays.eyeY1_plexon_calib_cellArray = binByStimIntervals(t_plexon, PlexET_ad_calib(:,8), stimTiming.stimIntervals);

%% Determine trials with good fixation
X_fixationSpot = cellfun(@(x) x(1), {trial.m_pt2iFixationSpot}', 'UniformOutput',false);
Y_fixationSpot = cellfun(@(x) x(2), {trial.m_pt2iFixationSpot}', 'UniformOutput',false);

goodFixationX = cellfun(@(x, x_fix) sum(abs(x - x_fix) < maxFixationErrorPix) / numel(x)...
    > minFixationDuration, KofikoET_cellArrays.Kofiko_Xpix_cellArray(2:2:end), X_fixationSpot) ;

goodFixationY = cellfun(@(y, y_fix) sum(abs(y - y_fix) < maxFixationErrorPix) / numel(y) ...
    > minFixationDuration, KofikoET_cellArrays.Kofiko_Ypix_cellArray(2:2:end), Y_fixationSpot) ;

goodFixationIdx = vertcat(trial.m_bMonkeyFixated) | (goodFixationX & goodFixationY);

%% Load stim matrices
tic;
fprintf('Loading stimuli\n')
[stim1_cellArray, stim2_cellArray, stim3_cellArray] = makeStimMatrix(stimpath, trial, LumScale);

discProbeTrialIdx =  strcmpi( {trial.m_strTrialType}', 'Disc Probe');
ccloudTrialIdx = strcmpi( {trial.m_strTrialType}', 'Dual Stim') & vertcat(trial.DualstimPrimaryuseRGBCloud) == 8;
hartleyTrialIdx = strcmpi( {trial.m_strTrialType}', 'Dual Stim') & vertcat(trial.DualstimPrimaryuseRGBCloud) == 6;

ccloudTrialIdx = ccloudTrialIdx & goodFixationIdx & [trial.m_aiStimulusArea]' > 2;
discProbeTrialIdx = discProbeTrialIdx & goodFixationIdx;
hartleyTrialIdx = hartleyTrialIdx & goodFixationIdx & [trial.m_aiStimulusArea]' > 2;

isTrialOfInterestIndices = {ccloudTrialIdx, discProbeTrialIdx, hartleyTrialIdx};
trialLabels = {'ccloud', 'discProbe', 'hartley'};

%% Build Robs
%Robs_strct = struct;

% Robs
if isfield(spkData, 'spkDataOffline')
    Robs_strct = buildRobs(spkData.spkDataOffline, stimTiming,upSampleFactor);
else
    Robs_strct_online = buildRobs(spkData.spkDataOnline, stimTiming,upSampleFactor);
end

for i = 1:numel(isTrialOfInterestIndices)
    isTrialOfInterest = isTrialOfInterestIndices{i};
    if sum(isTrialOfInterest) > 0
        stim_mats.stim1_matrix = horzcat(stim1_cellArray{isTrialOfInterest});
        stim_mats.stim2_matrix = horzcat(stim2_cellArray{isTrialOfInterest});
        stim_mats.stim3_matrix = horzcat(stim3_cellArray{isTrialOfInterest});

        %% resample eye signal at frame rate
        % NOTE: Without 'extrap' argument, there will be NANs:

        if isfield(spkData, 'spkDataOffline')

            data(i) = makeDataStruct(filenameP,...
                isTrialOfInterest,...
                g_strcts,...
                trial,...
                PlexET_cellArrays,...
                KofikoET_cellArrays,...
                stimTiming,...
                stim_mats,...
                spkData.spkDataOffline,...
                Robs_strct,...
                events,...
                ETdist_thresh,...
                trialLabels{i},...
                computerLocation);
        else
            data_online(i) = makeDataStruct(filenameP,...
                isTrialOfInterest,...
                g_strcts,...
                trial,...
                PlexET_cellArrays,...
                KofikoET_cellArrays,...
                stimTiming,...
                stim_mats,...
                spkData.spkDataOnline,...
                Robs_strct_online,...
                events,...
                ETdist_thresh,...
                trialLabels{i},...
                computerLocation);
        end

    else
    end
end

%% Process LFPs
if ~ skipLFP
    numDigitsInLastSpkChan = ceil(log10(length(pl2.SpikeChannels)));
    LFP_ad = [];
    for ch = 1:numel(pl2.SpikeChannels)
        [~,~,~,~, LFP_ad(ch,:)] = plx_ad_v(plexon_fname, ['FP' num2str(ch, ['%0' num2str(numDigitsInLastSpkChan) '.f'])]);
    end
end

%% Saving

% LFPs
if saving
    disp('Saving')
    if ~isdir(savepath)
        mkdir(savepath);
    end

    FullExpt_ET_filename = sprintf( '%s_FullExpt_ET.mat', filenameP);
    fixinfo_filename= sprintf('%s_fixinfo.mat', filenameP);

    % SAVE
    save(fullfile(savepath, fixinfo_filename), '-struct', 'ETdata', '-v7.3') % save fixinfo
    save(fullfile(savepath, FullExpt_ET_filename), 'PlexET_ad_calib', 'PlexET_times', '-v7.3'); % save FullExpt_ET

    try
        all_data = data; clear data
    catch
        all_data = data_online; clear data
    end
    for i = 1:numel(all_data)
        data = all_data(i);
        data_filename = sprintf('%s_%s_v10.mat', filenameP, data.primaryStimType);
        save(fullfile(savepath, data_filename),  '-struct', 'data', '-v7.3'); % save packaged cloud data

    end
    % save LFPS
    LFP_filename = sprintf('%s_LFP.mat', filenameP);
    save(fullfile(savepath, LFP_filename), 'LFP_ad', '-v7.3')

end

