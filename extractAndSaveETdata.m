function ETdata = extractAndSaveETdata

setPathsAndFlags;

%% Load kofiko data
g_strcts = loadKofikoStructs(mainKofiko_fname);
trial = loadKofikoTrialData(kofiko_subfolder,mainKofiko_fname,filenameP);
monkey_name = g_strcts.g_strctAppConfig.m_strctSubject.m_strName;

fprintf('Loading Kofiko eye signals and converting to plexon time\n')
B = KofikoPlexonStrobesLinReg(g_strcts, plexon_fname);

ETdata = extractFixInfo(trial, stimTiming);

FullExpt_ET_filename = sprintf( '%s_FullExpt_ET.mat', filenameP);
fixinfo_filename= sprintf('%s_fixinfo.mat', filenameP);

save(fullfile(savepath, fixinfo_filename), '-struct', 'ETdata', '-v7.3') % save fixinfo
save(fullfile(savepath, FullExpt_ET_filename), 'PlexET_ad_calib', 'PlexET_times', '-v7.3'); % save FullExpt_ET

end