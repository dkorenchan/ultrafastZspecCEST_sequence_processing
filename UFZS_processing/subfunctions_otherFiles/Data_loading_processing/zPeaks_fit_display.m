% zPeaks_fit_display: Coordinating function to fit peaks in the MTR 
% z-spectral plots to the desired peak-fitting function, then plot the 
% results
%
%   INPUTS:
%       results     -   Struct containing processed z-spectral data as well
%                       as other information about the dataset
%       pars        -   Struct containing other processing parameters,
%                       including pool names for z-peak fitting
%       pflgs       -   Struct containing values of logical flags for
%                       data processing options
%
%   OUTPUTS:
%       results     -   Struct comprised of the input results but now also
%                       containing results from z-peak fitting
%       ppars       -   Updated params: MT removed from .pools when
%                       pre-fitted as background (pflgs.MTprefitZ=true)
%
%   OPTION pflgs.MTprefitZ: if true and the MT pool is selected, MT is NOT
%   fit as a peak. Instead, the same MT pre-fit used for 1/Z fitting
%   (MTvsW1fit_Z: Henkelman model with ppars.MTlineshape, fitted jointly
%   across all B1 on the outer 2 ppm wings of each side) is performed, and
%   the resulting MT-only (1-Z_MT) curve is subtracted from (1-Z) as a
%   fixed additive background before fitting the remaining peaks.
%
function [results,ppars]=zPeaks_fit_display(results,ppars,pflgs)
set(0,'DefaultFigureWindowStyle','docked') %this will keep all fitting 
    %figs together
pvals=1:size(results.zspec,1); %list of (other) power indices to fit

% Set up fitting parameters, based upon which type of peaks
if strcmp(ppars.peaktype,'Pseudo-Voigt')
    disp('Performing Pseudo-Voigt peak fitting of z-spectra...')
    npar=6; % # of parameters defining each Pseudo-Voigt peak
    pfitvals=setPVPeakBounds;
elseif strcmp(ppars.peaktype,'Lorentzian')
    disp('Performing Lorentzian peak fitting of z-spectra...')
    npar=4; % # of parameters defining each Lorentzian peak
    pfitvals=setLPeakBounds;
end

% Optional MT pre-fit (same pipeline as invZ_R1cos2th_fit_display STEP 1)
if ~isfield(pflgs,'MTprefitZ')
    pflgs.MTprefitZ=false;
end
MT_1minusZ=zeros(size(results.zspec)); %MT background in (1-Z); zero = no prefit
if pflgs.MTprefitZ && any(strcmp(ppars.pools,'MT'))
    ppm=results.zspecppm;
    all_Zspec=results.zspec;

    % Prompt for T1 (needed by MT model; stored for later QUESP fitting)
    answer      = inputdlg({'Water 1H T1 (s):'}, 'MT pre-fitting: R1 parameter', 1, {'4.2'});
    results.T1w = str2double(answer{1});
    R1          = 1 / results.T1w;

    disp('***MT PRE-FIT: Fitting MT pool using high-ppm wings of the Z-spectrum...')
    if isfield(ppars,'MTwingStart') && ~isempty(ppars.MTwingStart) && ...
            ppars.MTwingStart > 0
        % User-specified wing start: fit MT only where |ppm| > MTwingStart
        if ppars.MTwingStart >= min(abs([min(ppm), max(ppm)]))
            error(['MT wing start (+/-' num2str(ppars.MTwingStart) ...
                ' ppm) is outside the z-spectrum window (' ...
                num2str(min(ppm),'%.2f') ' to ' num2str(max(ppm),'%.2f') ...
                ' ppm). Lower it or widen the ppm window.'])
        end
        FitParam.MT.ppmExclude  = [-ppars.MTwingStart, ppars.MTwingStart];
        disp(['***MT wings: |ppm| > ' num2str(ppars.MTwingStart) ' ppm'])
    else
        dppmWings               = 2;          % ppm range for each wing to fit for MT
        disp(['***Wing length on each side: ' num2str(dppmWings) ' ppm'])
        FitParam.MT.ppmExclude  = [round(min(ppm)+dppmWings), ...
                                   round(max(ppm)-dppmWings)];  % ppm range to exclude from MT fit
    end
    if FitParam.MT.ppmExclude(1)>-4
        warning(['You may have rNOE contamination in MT fitting! ' ...
            'Consider a wider z-spectrum ppm display window'])
    end
    if FitParam.MT.ppmExclude(2)<6
        warning(['You may have CEST peak contamination in MT fitting! ' ...
            'Consider a wider z-spectrum ppm display window'])
    end
    FitParam.MT.ppmReinclude    = [0, 0];     % sub-range within exclusion to re-include
    FitParam.MT.wtHigherSatAmpl = false;
    FitParam.MT.fixUndercut     = false;
    FitParam.MT.plot            = true;
    FitParam.MT.lineshape       = ppars.MTlineshape;
    FitParam.R1                 = R1;
    FitParam.Magfield           = results.omega_0_MHz;
    [FitResult_MT, ~] = MTvsW1fit_Z(ppm, all_Zspec, results.satT, FitParam);
    MT_Zfit = FitResult_MT.Z;
    % Ensure orientation matches all_Zspec (n_satpwr x n_ppm)
    if ~isequal(size(MT_Zfit), size(all_Zspec))
        MT_Zfit = MT_Zfit';
    end
    results.EstMT = FitResult_MT; % full MT fit result (model, coeffs, Z)
    MT_1minusZ = 1 - MT_Zfit;
    disp('***MT PRE-FIT: COMPLETE! MT will be used as fixed background in (1-Z).')
    % Remove MT from pool list since it is now encoded in the background
    ppars.pools = ppars.pools(~strcmp(ppars.pools, 'MT'));
else
    pflgs.MTprefitZ=false;
end

% If MT is to be fit to a super-Lorentzian, override MT fitting parameters
% accordingly
if pflgs.MTsuperLorentz
    pfitvals.MT=setSLPeakBounds;
    fixvals.MTsuperLorentz=true;
else
    fixvals.MTsuperLorentz=false;
end

% Set up variable fixvals to use for fixing/constraining values (NaN 
% for all values free to vary). If all Pseudo-Voigt peaks are to have 
% identical Lorentzian-Gaussian character (based upon 
% pflgs.PVcharconst), include a field fixvals.samePVchar=true (to be
% read in by ufzsMultiPeakFit.m)
for i = 1:numel(ppars.pools)
    results.peakfit.(ppars.pools{i})=zeros(size(results.zspec,1),1);
    results.peakLW_Hz.(ppars.pools{i})=zeros(size(results.zspec,1),1);
    fixvals.(ppars.pools{i})=NaN(npar,1);
end    
if strcmp(ppars.peaktype,'Pseudo-Voigt') && pflgs.PVcharconstr 
    %set flag to constrain peak character
    fixvals.samePVchar=true;
end

% If using offsets from specified power, move that power to the front
% of index list pvals
if pflgs.fix
    pvals = [ppars.fixind pvals(pvals ~= ppars.fixind)];
end

% Check for water, NOE, and MT pools specified, in order to fit first (if
% pflgs.water1st=true)
firstnames = ppars.pools(strcmp(ppars.pools,'water')|...
    strcmp(ppars.pools,'NOE')|strcmp(ppars.pools,'MT'));            

% Start loop for fitting z-spectra for each saturation power
ind_fits=cell(length(pvals),1);
for i = pvals

%         % If pflgs.phaseMTR=true, first add linear phase to the 
%         % spectrum such that the signal amplitudes at each end of the 
%         % spectrum are equal
%         if pflgs.phaseMTR
%             linphase=lsqnonlin(@(x) MTRphase(x,results.zspecppm,...
%                 1-squeeze(results.zspec(i,:))));
%             MTR=(1-squeeze(results.zspec(i,:))).*exp(-1i)
%         else
%         end

    % If pflgs.water1st=true, fit for water, NOE, and MT pools using 
    % negative ppm values only prior to fitting other peaks
    if pflgs.water1st
        fitspec=1-squeeze(results.zspec(i,:))-MT_1minusZ(i,:); %MT_1minusZ=0 unless pflgs.MTprefitZ
        EPfirst = ufzsMultiPeakFit(results.zspecppm, ...
            fitspec,results.omega_0_MHz,...
            firstnames,pfitvals,fixvals);
        for j = 1:numel(firstnames)
            fixvals.(firstnames{j}) = EPfirst.(firstnames{j});
        end
    end
    
    % Then, fit the rest of the peaks
    fitspec=1-squeeze(results.zspec(i,:))-MT_1minusZ(i,:); %MT_1minusZ=0 unless pflgs.MTprefitZ
    [results.EstParams{i},~,~,~,ind_fits{i}] = ufzsMultiPeakFit(...
        results.zspecppm,fitspec,results.omega_0_MHz,...
        ppars.pools,pfitvals,fixvals,ppars.ppmwt,true);
    title([ppars.peaktype ' fitting of z-spectrum, ' ...
        num2str(results.satT(i),'%1.2f') ' \muT (' ...
        num2str(results.satRadS(i),'%3.1f') ' rad/s)'])

    % Store peak amplitudes + LWs in results, and reset fixvals. If  
    % peak offsets will be fit only once, detect which power index they  
    % are fit for, then store peak offsets in fixvals. 
    for j = 1:numel(ppars.pools)
        name=ppars.pools{j};
        results.peakfit.(name)(i)=results.EstParams{i}.(name)(1);
%             if strcmp(pars.peaktype,'Pseudo-Voigt') %calculate FWHM from ind_fits
%                 PSshape_normd=ind_fits{i}.(name)./max(ind_fits{i}.(name));
%                 FWHM_ppmvals=results.zspecppm(abs(PSshape_normd-0.5)<1e-2);
%                 delta_ppm=abs(FWHM_ppmvals-circshift(FWHM_ppmvals,1));
%                 delta_ppm=abs(delta_ppm(2:end)); %remove 1st value, since it circles round
%                 maxind=find(delta_ppm==max(delta_ppm));
%                 ind_lr=floor(length(delta_ppm)/4);
%                 peakLW_ppm=sum(delta_ppm((maxind-ind_lr):(maxind+ind_lr)));
%             else
%                 peakLW_ppm=results.EstParams{i}.(name)(2);
%             end
%             results.peakLW_Hz.(name)(i)=peakLW_ppm*omega_0_MHz;
%                 %convert from ppm to Hz
        fixvals.(name)=NaN(npar,1);
        if pflgs.fix
            if strcmp(name,'MT') && pflgs.MTsuperLorentz
                fixvals.(name)(3)=results.EstParams{ppars.fixind}.(name)(3);
            else
                fixvals.(name)(end-1)=results.EstParams{ppars.fixind}.(name)(end-1); 
            end
        end
    end
end
results.indivFits=ind_fits;
% Add MT model coefficients to each per-power EstParams entry (as in 1/Z mode)
if pflgs.MTprefitZ
    for i = 1:size(results.zspec,1)
        results.EstParams{i}.MT = FitResult_MT.coeffs(:);
    end
end
set(0,'DefaultFigureWindowStyle','normal') %turn off figure docking
end