%% script for running SIT on a demo dataset
% This script should help users of the Shift-Invariant tri-linearity
% algorithm to get a first idea how the method can be applied and how the
% results can be interpreted. We hope this method is useful for your data
% analysis. Please refer to (https://doi.org/10.1002/cem.3501) for
% citation. 

load X12.mat % loading an intervall from a GC-MS measurement, 155 samples, 55 mass spectra, 286 mass channels
X = permute(X,[2,1,3]); % 1st mode is elutionprofile-mode, 2nd mode is sample-mode and 3rd mode is mass-spectral-mode

% defining the options
Fac = 3 % number of latent variables
options = [];
options.MaxIter     = 5000; % usually the models converge after less then 1000 iterations
options.ConvCrit    = 1e-09; % convergence criterion, this is quite low and may need to be adjusted if the data is more noisy
options.Constr      = [1 1]; % non-negativity constrainty in all modes
options.Init        = 0; % random initialization
options.InitLoads   = []; %
options.classify    = 0; % this is only relevant for PARADISe integration
options.PeakshapeCorrection = 1; % flexibilization of the tri-linearity constraint, useful when peak shapes change slightly
options.retentiontime = 1:size(X,2); % specifiy axis scaling for rt-mode

% run SIT on the demo data

m = SIT(X,Fac,options);


%% visualize the results

Xhat = permute(makeXfromABC(m.spectra,m.elutionprofiles,m.scores),[2,1,3]); % calculate Xhat (estimate of the original tensorial data) from the estimated factors
res = X-Xhat; % Calculate the residuals

figure;
subplot(2,3,1)
plot(squeeze(sum(X,3)),'Color',[0.3 0.3 0.3])
title('Original Data - TICs')
xlabel('retention index')
ylabel('TIC')
axis tight

subplot(2,3,2)
plot(squeeze(sum(Xhat,3)),'Color',[0.3 0.3 0.3])
title('Estimated Data - TICs')
xlabel('retention index')
ylabel('TIC')
axis tight

subplot(2,3,3)
plot(squeeze(sum(res,3)),'Color',[0.3 0.3 0.3])
title('Residuals - TICs')
xlabel('retention index')
ylabel('TIC')
axis tight


subplot(2,3,4)
plot(m.spectra,'LineWidth',1.2)
title('Estimated mass spectra')
xlabel('mz-index')
ylabel('rel. abundance')
axis tight

subplot(2,3,5)
col = {[0 0.4470 0.7410];[0.8500 0.3250 0.0980];[0.9290 0.6940 0.1250]};
for i = 1:Fac
    hold on
    plot((squeeze(m.elutionprofiles(:,i,:))'.*m.scores(:,i))','LineWidth',1.2,'Color',col{i})
end
title('Estimated elution profiles')
xlabel('rt-index')
ylabel('rel. abundance')
axis tight

subplot(2,3,6)
plot(m.scores,'LineWidth',1.2)
title('Estimated scores')
xlabel('samples')
ylabel('rel. peak areas')
axis tight

%% function

function [X] = makeXfromABC(A,B,C)

na = size(A,1);
nb = size(B,1);
nc = size(C,1);
ncomp = size(C,2);

X = zeros(na,nb,nc);
for i = 1:nc
    Di = zeros(ncomp,ncomp);
    for ii = 1:ncomp
        Di(ii,ii) = C(i,ii);
    end
    X(:,:,i) = A*Di*B(:,:,i)';
end

X = permute(X,[3,2,1]);
end