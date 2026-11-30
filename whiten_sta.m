STA_sz = size(STA.DKL); % num cells x NY x NX x chrom chans x num lags
stim_sz = size(data(1).stim); % NY x NX x num chrom chans x num frames

stimDKL = data(1).stim;
stimCC = T_DKL2CC *reshape(permute(single(data(1).stim), [3 1 2 4]), 3,[]);
stimCC = reshape(stimCC, stim_sz([3,1,2,4])); % num chrom chans x NY x NX x num frames
stimCC = permute(stimCC, [2 3 1 4]);

spatial_corrMat = corr(reshape(permute(reshape(single(stimDKL), 60,60,prod(size(stimCC, 3:4))), [3 1 2]), [], 60*60));

lambda = 25;
R_reg = spatial_corrMat + lambda*eye(3600);

STA_DKL_spatial_whitened = R_reg \ transpose(reshape(permute(reshape(permute(STA.DKL, [2 3 1 4 5]), 60,60,[]), [3 1 2]),[],60*60));

STA_DKL_spatial_whitened =permute(reshape(STA_DKL_spatial_whitened, 60,60,34,3,10), [3 1 2 4 5]);

%% convert DKL to CC
rx   = 0.6280;
ry   = 0.3310;
gx   = 0.3059;
gy   = 0.5826;
bx   = 0.1639;
by   = 0.0617;
R_maxLumCdm2 = 18.6469;
G_maxLumCdm2 = 75.8449;
B_maxLumCdm2 = 10.5313;
xyMat = [rx ry; gx gy; bx by];
lumMat = [R_maxLumCdm2;G_maxLumCdm2; B_maxLumCdm2];
T_DKL2CC = compute_T_DKL2CC('lumMat', lumMat, 'xyMat', xyMat);

STA_CC = T_DKL2CC * reshape(permute(STA_DKL_spatial_whitened, [4 1 2 3 5]),3,[]);
STA_CC = permute(reshape(STA_CC, STA_sz([4 1 2 3 5])), [2 3 4 1 5]);

%% this is good
CC_corrMat = corr(transpose(reshape(permute(stimCC, [3 1 2 4]), 3,[])));

% chromatic whitening

STA_CC_chrom_whitened = CC_corrMat \ reshape(permute(STA_CC, [4 1 2 3 5]),3,[]);
STA_CC_chrom_whitened = permute(reshape(STA_CC_chrom_whitened,  STA_sz([4 1 2 3 5])), [2 3 4 1 5]);

% spatial_corrMat=  corr(reshape(permute(reshape(stimCC, 60,60,prod(size(stimCC, 3:4))), [3 1 2]), [], 60*60));
% 
% lambda = 25;
% 
% R_reg = spatial_corrMat + lambda*eye(3600);
% 
% %STA_CC_chrom_spatial_whitened =  spatial_corrMat  \transpose(reshape(permute(reshape(permute(STA_CC_chrom_whitened, [2 3 1 4 5]), 60,60,[]), [3 1 2]),[],60*60));
% 
% 
% STA_CC_chrom_spatial_whitened = R_reg \ transpose(reshape(permute(reshape(permute(STA_CC_chrom_whitened, [2 3 1 4 5]), 60,60,[]), [3 1 2]),[],60*60));
% 
% STA_CC_chrom_spatial_whitened =permute(reshape(STA_CC_chrom_spatial_whitened, 60,60,34,3,10), [3 1 2 4 5]);
% 
% 
% 
% 
% 
% 
% 
% 
% 
% 
% 
% 
