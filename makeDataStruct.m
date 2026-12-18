function data = makeDataStruct(filenameP, isTrialOfInterest,g_strcts, trial, ...
    PlexET_cellArrays, KofikoET_cellArrays, stimTiming, stim_mats,...
    spkDataXline, Robs_strct, events, ETdist_thresh, trialLabel, computerLocation)

[spikeIDs, spike_ts_sorted] = renumberSpikeIDs(Robs_strct, spkDataXline, trial, stimTiming, isTrialOfInterest);
%% %%%%%%%%%%%% Format output like PackageCloud %%%%%%%%%%%%
% Get trial IDs (insane that there are trial numbers and IDs....)

% Dual stim specific

if any(strcmpi(trialLabel, {'ccloud'}))

    %TrialIDPerFrame = cellfun(@(x, y) repelem(x, y), {trial.TrialID}', num2cell(stimTiming.numFrames), 'UniformOutput', false);
    %useBinaryPerFrame = cellfun(@(x, y) repelem(x, y), {trial.usebinary}', num2cell(stimTiming.numFrames), 'UniformOutput', false);

    trialID = repelem([trial(isTrialOfInterest).TrialID], stimTiming.numFrames(isTrialOfInterest));
    cloud_binary = repelem([trial(isTrialOfInterest).usebinary], stimTiming.numFrames(isTrialOfInterest));

    try
        cloud_scale = repelem([trial(isTrialOfInterest).spatialscale], stimTiming.numFrames(isTrialOfInterest));
    catch
        spatialscale_buffer = g_strcts.g_astrctAllParadigms{1}.DualstimScale.Buffer;
        spatialscale_TS = g_strcts.g_astrctAllParadigms{1}.DualstimScale.TimeStamp;
        spatialscale = nan(size(trial));
        for i = 1:numel(spatialscale_buffer)
            spatialscale([trial.m_fImageFlipON_TS_Kofiko]' >= spatialscale_TS(i)) = spatialscale_buffer(i);
        end

        cloud_scale = repelem(spatialscale, stimTiming.numFrames(isTrialOfInterest));

    end

    %BlockIDPerFrame =  cellfun(@(x, y) repelem(x, y), {trial.BlockID}', num2cell(stimTiming.numFrames), 'UniformOutput', false);
    %StimulusAreaPerFrame =  cellfun(@(x, y) repelem(x, y), {trial.m_aiStimulusArea}', num2cell(stimTiming.numFrames), 'UniformOutput', false);
    %DualstimPrimaryuseRGBCloudPerFrame = cellfun(@(x, y) repelem(x, y),{trial.DualstimPrimaryuseRGBCloud}', num2cell(stimTiming.numFrames), 'UniformOutput', false);

    blockID = repelem([trial(isTrialOfInterest).BlockID], stimTiming.numFrames(isTrialOfInterest));
    cloud_area = repelem([trial(isTrialOfInterest).m_aiStimulusArea], stimTiming.numFrames(isTrialOfInterest));
    stimtype = repelem([trial(isTrialOfInterest).DualstimPrimaryuseRGBCloud], stimTiming.numFrames(isTrialOfInterest));

else
    trialID = nan(1, sum(stimTiming.numFrames(isTrialOfInterest)));
    cloud_binary = nan(1, sum(stimTiming.numFrames(isTrialOfInterest)));
    cloud_scale = nan(1, sum(stimTiming.numFrames(isTrialOfInterest)));
    blockID = nan(1, sum(stimTiming.numFrames(isTrialOfInterest)));
    cloud_area = nan(1, sum(stimTiming.numFrames(isTrialOfInterest)));
    stimtype = nan(1, sum(stimTiming.numFrames(isTrialOfInterest)));

end

% Disc probe specific
if strcmpi(trialLabel, 'discProbe')
    %DiscDiameterPerFrame =  cellfun(@(x, y) repelem(x, y), {trial.m_iDiscDiameter}', num2cell(stimTiming.numFrames), 'UniformOutput', false);
    disc_diameter = repelem([trial(isTrialOfInterest).m_iDiscDiameter], stimTiming.numFrames(isTrialOfInterest));
else
    disc_diameter =nan(1, sum(stimTiming.numFrames(isTrialOfInterest)));
end

%%  Eye tracking
X_fixationSpot = cellfun(@(x) x(1), {trial.m_pt2iFixationSpot}', 'UniformOutput',false);
Y_fixationSpot = cellfun(@(x) x(2), {trial.m_pt2iFixationSpot}', 'UniformOutput',false);

% UseLeyePerFrame = cellfun(@(x, y) repelem(x, y), {trial.UseLeye}', num2cell(stimTiming.numFrames), 'UniformOutput', false);
% UseReyePerFrame = cellfun(@(x, y) repelem(x, y), {trial.UseReye}', num2cell(stimTiming.numFrames), 'UniformOutput', false);

useLeye = repelem([trial(isTrialOfInterest).UseLeye], stimTiming.numFrames(isTrialOfInterest));
useReye = repelem([trial(isTrialOfInterest).UseReye], stimTiming.numFrames(isTrialOfInterest));

Kofiko_Xpix_frameRate_cellArray = ...
    cellfun(@(t,x, start, stop, fixspot, n) interp1(t, x - fixspot, linspace(start, stop, n), 'linear'),...
    KofikoET_cellArrays.Kofiko_ET_TS_PlexonTime_cellArray(2*find(isTrialOfInterest)),...
    KofikoET_cellArrays.Kofiko_Xpix_cellArray(2*find(isTrialOfInterest)),...
    num2cell(stimTiming.stimStartTimes(isTrialOfInterest)),...
    num2cell(stimTiming.stimStopTimes(isTrialOfInterest)),...
    X_fixationSpot(isTrialOfInterest),...
    num2cell(stimTiming.numFrames(isTrialOfInterest)), ...
    'UniformOutput', false);

Kofiko_Ypix_frameRate_cellArray = ...
    cellfun(@(t,y, start, stop, fixspot, n) interp1(t, y - fixspot, linspace(start, stop, n), 'linear'),...
    KofikoET_cellArrays.Kofiko_ET_TS_PlexonTime_cellArray(2*find(isTrialOfInterest)),...
    KofikoET_cellArrays.Kofiko_Ypix_cellArray(2*find(isTrialOfInterest)),...
    num2cell(stimTiming.stimStartTimes(isTrialOfInterest)),...
    num2cell(stimTiming.stimStopTimes(isTrialOfInterest)),...
    Y_fixationSpot(isTrialOfInterest),...
    num2cell(stimTiming.numFrames(isTrialOfInterest)), ...
    'UniformOutput', false);

%ETgains
ETgains = [g_strcts.g_strctEyeCalib.GainX.Buffer(end), g_strcts.g_strctEyeCalib.GainY.Buffer(end)];

%ETstim_location
ETstim_location =  [trial(find(isTrialOfInterest,1, 'last')).secondarystim_bar_rect;...
    trial(find(isTrialOfInterest,1, 'last')).tertiarystim_bar_rect];

% ETtrace
ETtrace = [[Kofiko_Xpix_frameRate_cellArray{:}]; [Kofiko_Ypix_frameRate_cellArray{:}]];

%ETtrace_raw
ETtrace_raw = transpose([vertcat(PlexET_cellArrays.eyeX2_plexon_calib_cellArray{2*find(isTrialOfInterest)}),...
    vertcat(PlexET_cellArrays.eyeY2_plexon_calib_cellArray{2*find(isTrialOfInterest)}),...
    vertcat(PlexET_cellArrays.eyeX1_plexon_calib_cellArray{2*find(isTrialOfInterest)}),...
    vertcat(PlexET_cellArrays.eyeY2_plexon_calib_cellArray{2*find(isTrialOfInterest)}),...
    vertcat(PlexET_cellArrays.pupil2_plexon_cellArray{2*find(isTrialOfInterest)}),...
    vertcat(PlexET_cellArrays.pupil1_plexon_cellArray{2*find(isTrialOfInterest)})]);

%Robs

nSU = numel(Robs_strct.SU_clusters);
nMU = numel(Robs_strct.MU_clusters);

% Get Robs for trials of intrerest

frames_OnTrialsOfInterest_bool = repelem(isTrialOfInterest, stimTiming.numFrames);

RobsSU = Robs_strct.Robs(1:nSU,frames_OnTrialsOfInterest_bool);

%RobsMU
RobsMU = Robs_strct.Robs(nSU+1:end,frames_OnTrialsOfInterest_bool);

%RobsMU_probe_ID
RobsMU_probe_ID = transpose(Robs_strct.MU_chans);

%RobsMU_rating
RobsMU_rating = [];
%blockID

% Robs_probe_ID
Robs_probe_ID = transpose(Robs_strct.SU_chans);

%Robs rating
Robs_rating =[];
%blockID = [BlockIDPerFrame{isTrialOfInterest}];

%block_inds
block_inds = [cumsum(stimTiming.numFrames(isTrialOfInterest))' - (stimTiming.numFrames(find(isTrialOfInterest,1,'first'))-1); cumsum(stimTiming.numFrames(isTrialOfInterest))'];

%datafilts
datafilts = ones(size(RobsSU));

%datafiltsMU
datafiltsMU = ones(size(RobsMU));

%dt
dt = 1/60.0;

%electrode_info
electrode_info =[];

%exptdate and exptname
exptdate = filenameP(1:6);
exptname = filenameP;

%fix_location
fix_location = unique(vertcat(trial(isTrialOfInterest).m_pt2iFixationSpot), 'rows');

%fix_size
fix_size = [trial(find(isTrialOfInterest, 1, 'last')).m_fFixationSizePix] -1;

%pixel_size
pixel_size = 1;

%sacc_inds
sacc_inds=[];

stimW = 60;
stimH = 60;

stim = stim_mats.stim1_matrix;
stim2 = stim_mats.stim2_matrix;
stim3 = stim_mats.stim3_matrix;
if any(strcmpi(trialLabel, {'ccloud'}))
    stim = reshape(stim, stimH,stimW,3,[]);
    stim2 = reshape(stim2, stimH,stimW,3,[]);
    stim3 = reshape(stim3, stimH,stimW,3,[]);
end

%stim_area
if any(strcmpi(trialLabel, {'ccloud', 'hartley'}))
    stim_area = repelem([trial(isTrialOfInterest).m_aiStimulusArea], stimTiming.numFrames(isTrialOfInterest));
else
    stim_area = repelem([trial(isTrialOfInterest).m_iDiscDiameter], stimTiming.numFrames(isTrialOfInterest));
end

stim2_area =  repelem([trial(isTrialOfInterest).m_aiSecondaryStimulusArea], stimTiming.numFrames(isTrialOfInterest));

%stim_location
%modal_stim_area = mode([trial(isTrialOfInterest).m_aiStimulusArea]');

hartley_sideLength = nan;
hartley_scalar = nan;
hartley_method = nan;

if strcmpi(trialLabel, 'hartley')
    hartley_dims = size(g_strcts.g_astrctAllParadigms{1}.hartleyset.hartleys);
    hartley_sideLength = hartley_dims(1);
    hartley_scalar = median(stim_area) / hartley_sideLength;
end


% figure out how Hartley was made
% if strcmpi(trialLabel, 'hartley')
%     hartley_dims = size(g_strcts.g_astrctAllParadigms{1}.hartleyset.hartleys);
%     hartley_sideLength = hartley_dims(1);
%     hartley_scalar = median(stim_area) / hartley_sideLength;
%     % figure out hartley method
%     H = g_strcts.g_astrctAllParadigms{1}.hartleyset.hartleys;
%     H1 = makeHartleyFromParams(g_strcts.g_astrctAllParadigms{1}.hartleyset.hartleys60_meta', hartley_sideLength, hartley_scalar, 1);
%     H2 = makeHartleyFromParams(g_strcts.g_astrctAllParadigms{1}.hartleyset.hartleys60_meta', hartley_sideLength, hartley_scalar, 2);
%     H1 = permute(H1, [1 2 4 3]);
%     H2 = permute(H2, [1 2 4 3]);
% 
% else
% end
%% Stimulus area and location
if any(strcmpi(trialLabel, {'ccloud'}))
    try
        TiledStimulusRect = cat(3, trial(isTrialOfInterest).m_aiTiledStimulusRect);
    catch
        TiledStimulusRect = cat(3, trial(isTrialOfInterest).m_aiStimulusRect);
    end

    medianTiledStimulusRect = median(TiledStimulusRect, 3, 'omitnan');

    median_stim_area = medianTiledStimulusRect(3) - medianTiledStimulusRect(1);

    % stim_location is [x, y, width, height] where x and y are coordinates
    % of bottom left corner
    stim_location = [medianTiledStimulusRect(:,1:2) medianTiledStimulusRect(:,1:2)+median_stim_area];

    % stim delta
    stim_location_deltas = TiledStimulusRect(1,1:2,:) - medianTiledStimulusRect(1,1:2);
    stim_location_deltas = transpose(reshape(stim_location_deltas,2, []));

elseif any(strcmpi(trialLabel, {'discProbe', 'hartley'}))
    StimulusRect = cat(3, trial(isTrialOfInterest).m_aiStimulusRect);
    medianStimRect = median(StimulusRect,3, 'omitnan');
    median_stim_area = medianStimRect(3) - medianStimRect(1);
    stim_location = [medianStimRect(:,1:2) medianStimRect(:,1:2)+median_stim_area];
    stim_location_deltas = StimulusRect(1,1:2,:) - medianStimRect(1,1:2);
    stim_location_deltas = transpose(reshape(stim_location_deltas,2, []));

end

%% Secondary stim 
try
    try
        TiledStimulusRect = cat(3, trial(isTrialOfInterest).m_aiTiledSecondaryStimulusRect);
    catch
        TiledStimulusRect = cat(3, trial(isTrialOfInterest).m_aiSecondaryStimulusRect);
    end
catch
    tempArea = [trial(isTrialOfInterest).m_aiSecondaryStimulusArea]';
    tempCenter = vertcat(trial(isTrialOfInterest).m_aiCenterOfSecondaryStimulus);

    % get in PTB format [left, top, right, bottom

    left = tempCenter(1) - tempArea/2;
    top = tempCenter(2) - tempArea/2;
    right = tempCenter(1) + tempArea/2;
    bottom = tempCenter(2) + tempArea/2;
    TiledStimulusRect = [left, top, right, bottom];

end

medianTiledStimulusRect = median(TiledStimulusRect, 3, 'omitnan');

median_stim2_area = medianTiledStimulusRect(3) - medianTiledStimulusRect(1);

% stim_location is [x, y, width, height] where x and y are coordinates
% of bottom left corner
stim2_location = [medianTiledStimulusRect(:,1:2) medianTiledStimulusRect(:,1:2)+median_stim2_area];

% stim delta
stim2_location_deltas = TiledStimulusRect(1,1:2,:) - medianTiledStimulusRect(1,1:2);
stim2_location_deltas = transpose(reshape(stim2_location_deltas,2, []));




%% Tertiary stim

try
    try
        TiledStimulusRect = cat(3, trial(isTrialOfInterest).m_aiTiledTertiaryStimulusRect);
    catch
        TiledStimulusRect = cat(3, trial(isTrialOfInterest).m_aiTertiaryStimulusRect);
    end
catch

     tempArea = [trial(isTrialOfInterest).m_aiSecondaryStimulusArea]'; % sic, there is no m_aiTertiaryStimulusArea field
    tempCenter = vertcat(trial(isTrialOfInterest).m_aiCenterOfTertiaryStimulus);

    % get in PTB format [left, top, right, bottom

    left = tempCenter(1) - tempArea/2;
    top = tempCenter(2) - tempArea/2;
    right = tempCenter(1) + tempArea/2;
    bottom = tempCenter(2) + tempArea/2;
    TiledStimulusRect = [left, top, right, bottom];

end
medianTiledStimulusRect = median(TiledStimulusRect, 3, 'omitnan');

median_stim3_area = medianTiledStimulusRect(3) - medianTiledStimulusRect(1);

% stim_location is [x, y, width, height] where x and y are coordinates
% of bottom left corner
stim3_location = [medianTiledStimulusRect(:,1:2) medianTiledStimulusRect(:,1:2)+median_stim3_area];

% stim delta
stim3_location_deltas = TiledStimulusRect(1,1:2,:) - medianTiledStimulusRect(1,1:2);
stim3_location_deltas = transpose(reshape(stim3_location_deltas,2, []));

%%

%valid_data
totalFrames = sum(stimTiming.numFrames(isTrialOfInterest));
tvec=1:totalFrames;
Block_offsetinds = block_inds(2,:);

bad_inds_block=sort([block_inds(1,:), block_inds(1,:)+1, block_inds(1,:)+2,block_inds(1,:)+3,block_inds(1,:)+4,block_inds(1,:)+5,block_inds(1,:)+6],1);

bad_inds_fix = unique([find(abs(ETtrace(1,:))>ETdist_thresh),find(abs(ETtrace(2,:))>ETdist_thresh)]);
bad_inds_all = unique([bad_inds_block,bad_inds_fix,bad_inds_fix-1, bad_inds_fix-2, bad_inds_fix+1, bad_inds_fix+2]); % remove indices immediately preceding and following eye movement artifacts
use_inds_fix=setdiff(tvec,bad_inds_all);

% find sequences less than 10 due to eye movement removal, and exclude them
% to avoid clogging up the modeling pipeline with tiny snippets
diffs=diff([1,use_inds_fix]);
[~,X]=find(diff(diffs)<10);
for k= X, use_inds_fix(diffs(k):diffs(k+1)-1)=0; end
use_inds_fix(use_inds_fix==0)=[];

valid_data = use_inds_fix;


%% Make list of reward times on each trial

% juice times in plexon time
trial_start_ts = stimTiming.stimStartTimes';
trial_start_ts = trial_start_ts(isTrialOfInterest);

REW_ON_ts = events.timeStamps(events.strobeNumber == g_strcts.g_strctSystemCodes.m_iJuiceON);
REW_OFF_ts = events.timeStamps(events.strobeNumber == g_strcts.g_strctSystemCodes.m_iJuiceOFF);

reward_on_ts = [];
reward_off_ts = [];

if computerLocation < -100
    [~, ~, rew_off_bin] = histcounts(REW_OFF_ts, stimTiming.stimIntervals);
    REW_OFF_cellArray = accumarray(rew_off_bin(:)+1,...
        REW_OFF_ts(:),...
        [nBins + 1,1],...
        @(x){x},...
        {[]});

    [~, ~, rew_on_bin] = histcounts(REW_ON_ts, stimTiming.stimIntervals);
    REW_ON_cellArray = accumarray(rew_on_bin(:)+1,...
        REW_ON_ts(:),...
        [nBins + 1,1],...
        @(x){x},...
        {[]});

    REW_ON_cellArray = cellfun(@(rewardTime, trialStartTime) rewardTime - trialStartTime, REW_ON_cellArray, REW_OFF_cellArray);

    reward_on_ts = vertcat(REW_ON_cellArray{2*find(isTrialOfInterest)});
    reward_off_ts = vertcat(REW_OFF_cellArray{2*find(isTrialOfInterest)});
else
    for tr = 1:length(trial_start_ts)
        t = trial_start_ts(tr);
        % Identify reward times for the current trial
        rewardON = REW_ON_ts(REW_ON_ts >= t & REW_ON_ts < t+4.0);
        rewardOFF = REW_OFF_ts(REW_OFF_ts >= t & REW_OFF_ts < t+4.0);
        for ii=1:length(rewardON)
            reward_on_ts(end+1) = rewardON(ii)-t + 4*(tr-1);
        end
        for ii=1:length(rewardOFF)
            reward_off_ts(end+1) = rewardOFF(ii)-t + 4*(tr-1);
        end
    end
end

%% Add fields to data struct
data.ETgains = ETgains;
data.ETstim_location = ETstim_location;
data.ETtrace = ETtrace;
data.ETtrace_raw = ETtrace_raw;
data.Robs = RobsSU;
data.RobsMU = RobsMU;
data.RobsMU_probe_ID = RobsMU_probe_ID;
data.RobsMU_rating = RobsMU_rating;
data.Robs_probe_ID = Robs_probe_ID;
data.Robs_rating = [];
data.blockID = blockID;
data.block_inds = block_inds;
data.cloud_area = cloud_area;
data.cloud_binary = cloud_binary;
data.cloud_scale = cloud_scale;
data.datafilts = datafilts;
data.datafiltsMU = datafiltsMU;
data.disc_diameter = disc_diameter; % added 8/4/26 by mjg
data.dt = dt;
data.electrode_info = electrode_info;
data.exptdate = exptdate;
data.exptname = exptname;
data.fix_location = fix_location;
data.fix_size = fix_size;
data.pixel_size = pixel_size;
data.sacc_inds = sacc_inds;
data.spikeIDs = spikeIDs;
data.spike_ts = spike_ts_sorted;
data.stim = stim;
data.stim2 = stim2;
data.stim3 = stim3;
data.stim_area = stim_area;
data.stim2_area = stim2_area;
data.stim_location = stim_location;
data.stim_location_deltas = stim_location_deltas;
data.stim2_location_deltas = stim2_location_deltas;
data.stim3_location_deltas = stim3_location_deltas;
%data.stimscale = stimscale;
data.stimtype = stimtype;
data.trialID = trialID;
data.trial_start_ts = trial_start_ts;
data.useLeye = useLeye;
data.useReye = useReye;
data.reward_on_ts = reward_on_ts;
data.reward_off_ts = reward_off_ts;
data.valid_data = valid_data;
data.primaryStimType = trialLabel;
data.SU_clusters = Robs_strct.SU_clusters';
data.MU_clusters = Robs_strct.MU_clusters';
data.SU_chans = Robs_strct.SU_chans';
data.MU_chans = Robs_strct.MU_chans';
data.SU_arrays= Robs_strct.SU_arrays';
data.MU_arrays = Robs_strct.MU_arrays';
data.hartley_sideLength = hartley_sideLength;
data.hartley_scalar = hartley_scalar;
data.date_processed = datetime('now');
data.user = char(java.lang.System.getProperty('user.name'));
%data.hartley_method = hartley_method;
end