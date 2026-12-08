function varargout = process_segment_mem( varargin )
% process_segment_mem: segment cortex based on MSP segmentation

% @=============================================================================
% This software is part of the Brainstorm software:
% http://neuroimage.usc.edu/brainstorm
% 
% Copyright (c)2000-2014 University of Southern California & McGill University
% This software is distributed under the terms of the GNU General Public License
% as published by the Free Software Foundation. Further details on the GPL
% license can be found at http://www.gnu.org/copyleft/gpl.html.
% 
% FOR RESEARCH PURPOSES ONLY. THE SOFTWARE IS PROVIDED "AS IS," AND THE
% UNIVERSITY OF SOUTHERN CALIFORNIA AND ITS COLLABORATORS DO NOT MAKE ANY
% WARRANTY, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO WARRANTIES OF
% MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE, NOR DO THEY ASSUME ANY
% LIABILITY OR RESPONSIBILITY FOR THE USE OF THIS SOFTWARE.
%
% For more information type "brainstorm license" at command prompt.
% =============================================================================@
%
% Authors: Edouard Delaire, 2026

eval(macro_method);
end

%% ===== GET DESCRIPTION =====
function sProcess = GetDescription()
    % ===== PROCESS =====
    % Description the process
    sProcess.Comment     = 'Segment cortex';
    sProcess.Category    = 'Custom';
    sProcess.SubGroup    = {'EPI', 'GLM'};
    sProcess.Index       = 2300-1;

    % Definition of the input accepted by this process
    sProcess.InputTypes  = {'data'};
    sProcess.OutputTypes = {'data'};
    sProcess.nInputs     = 1;
    sProcess.nMinFiles   = 1;
    sProcess.isSeparator = 1;
    % Options: Comment
    sProcess.options.comment.Comment = 'Comment: ';
    sProcess.options.comment.Type    = 'text';
    sProcess.options.comment.Value   = '';
    % Options: MEM options
    sProcess.options.mem.Comment = {'panel_brainentropy', 'Source estimation options: '};
    sProcess.options.mem.Type    = 'editpref';
    sProcess.options.mem.Value   = be_main;
    % Option: Sensors selection
    sProcess.options.sensortypes.Comment = 'Sensor types:&nbsp;&nbsp;&nbsp;&nbsp;';
    sProcess.options.sensortypes.Type    = 'text';
    sProcess.options.sensortypes.Value   = 'MEG, MEG MAG, MEG GRAD, EEG';

    % === SCOUTS SELECTION ===
    sProcess.options.scoutsel.Comment    = 'Constraint segmentation to FOV';
    sProcess.options.scoutsel.Type       = 'scout_confirm';
    sProcess.options.scoutsel.Value      = {};
end

%% ===== FORMAT COMMENT =====
function Comment = FormatComment(sProcess)
    Comment = sProcess.Comment;
end

%% ===== RUN =====
function OutputFiles = Run(sProcess, sInputs)
    OutputFiles = {};
    
    % Get options edited by the user
    if ~isfield(sProcess.options.mem.Value, 'MEMpaneloptions') || isempty(sProcess.options.mem.Value.MEMpaneloptions)
        fprintf('\n\n***\tError in BEst process\t***\n\tyou MUST edit options before lauching the MEM.\n\n')
        return
    end

    % Inverse options
    OPTIONS = Compute();
    OPTIONS.InverseMethod   = 'mem';
    OPTIONS.Comment         = sProcess.options.comment.Value;
    OPTIONS.MEMpaneloptions = sProcess.options.mem.Value.MEMpaneloptions;
    OPTIONS.DataTypes       = strsplit(strrep(sProcess.options.sensortypes.Value,' ',''), ',');
    OPTIONS.DisplayMessages = 0;
    OPTIONS.FOV             = sProcess.options.scoutsel.Value;

    % Prepare input
    iStudies = [sInputs.iStudy];
    iDatas   = [sInputs.iItem];

    % ===== START COMPUTATION =====
    [OutputFiles, errMessage] = Compute(iStudies, iDatas, OPTIONS);

    % Report errors 
    if ~isempty(errMessage)
        if isempty(AllFiles)
            bst_report('Error', sProcess, sInputs, errMessage);
        else
            bst_report('Warning', sProcess, sInputs, errMessage);
        end
    end
end

%% ===== COMPUTE INVERSE SOLUTION =====
% USAGE:      OPTIONS = Compute()
%         OutputFiles = Compute(iStudies, iDatas, OPTIONS)
%
function [OutputFiles, errMessage] = Compute(iStudies, iDatas, initOPTIONS)
    % Initialize returned variables
    OutputFiles = {};
    errMessage  = [];

    % Default options settings
    Def_OPTIONS = struct(...
        'InverseMethod',       'mem', ... % A string that specifies the imaging method
        'InverseMeasure',      '', ...
        'SourceOrient',        'fixed', ...
        'DataTypes',           [], ...     % Cell array of strings: list of modality to use for the reconstruction (MEG, MEG GRAD, MEG MAG, EEG)
        'Comment',             '', ...     % Inverse solution description (optional)
        'DisplayMessages',     1, ...
        'ComputeKernel',       0);  

    % Return default options
    if (nargin < 2)
        OutputFiles = Def_OPTIONS;
        return;
    end
    % Use default options
    if (nargin < 3) || isempty(initOPTIONS)
        initOPTIONS = Def_OPTIONS;
    end
    % Fill missing ones with default values
    initOPTIONS = struct_copy_fields(initOPTIONS, Def_OPTIONS, 0);
    cleanupObj  = onCleanup(@() cleanupRoutine());

    % ===== CHECK INPUT INFORMATION =====
    errMessage = CheckInputs(iStudies, iDatas, initOPTIONS);
    if ~isempty(errMessage)
        return;
    end
    
    % Interface to edit options
    if initOPTIONS.DisplayMessages
        MethodOptions = gui_show_dialog('MEM options', @panel_brainentropy, [], [],  be_main());
        % Canceled by user
        if isempty(MethodOptions)
            return
        end
        initOPTIONS = struct_copy_fields(initOPTIONS, MethodOptions, 1);
    end

    % Set file comment 
    [Comment, strMethod] = GetModalityComment(initOPTIONS);
    DataTypes = initOPTIONS.DataTypes;

    % ===== LOAD BASELINE =====
    Baseline = LoadBaseline(initOPTIONS);

    % ===== LOOP ON INPUT FILES =====
    bst_progress('start', 'Compute sources', 'Initialize...', 0, 3*length(iStudies) + 1);
    bst_progress('setimage', 'plugins/brainentropy_logo.png');
    
    for iEntry = 1:length(iStudies)
        % Get study structure
        iStudy = iStudies(iEntry);
        sStudy = bst_get('Study', iStudy);

        % ===== LOAD DATA FILES =====
        bst_progress('text', 'Loading data...');
        DataFile    = sStudy.Data(iDatas(iEntry)).FileName;
        DataMat     = in_bst_data(DataFile, 'ChannelFlag', 'Time', 'nAvg', 'Leff', 'F');

        % Get channel file for study
        [sChannel, iStudyChannel]   = bst_get('ChannelForStudy', iStudy);
        ChannelMat                  = in_bst_channel(sChannel.FileName, 'Channel', 'Projector');

        % ===== CHANNEL FLAG =====
        % Get the list of good channels
        GoodChannel = good_channel(ChannelMat.Channel, DataMat.ChannelFlag, DataTypes);
        if isempty(GoodChannel)
            errMessage = [ 'No good channels available.' 10];
            break;
        end
        
        % Get channel study
        sStudyChannel = bst_get('Study', iStudyChannel);
        
        % ===== LOAD HEAD MODEL =====
        bst_progress('text', 'Loading head model...');
        bst_progress('inc', 1);
        HeadModelFile   = sStudyChannel.HeadModel(sStudyChannel.iHeadModel).FileName;
        HeadModel       = LoadHeadModel(HeadModelFile);

        % Load reference scout.
        if ~isempty(initOPTIONS.FOV)        
            atlas_name = initOPTIONS.FOV{1};
            ROI_name = initOPTIONS.FOV{2}{1};

            sCortex = in_tess_bst(HeadModel.SurfaceFile);
    
            sAtlas = sCortex.Atlas(strcmp({sCortex.Atlas.Name}, atlas_name));
            sROI = sAtlas.Scouts(strcmp({sAtlas.Scouts.Label}, ROI_name));
            HeadModel.GoodVertex = sROI.Vertices;
        end

        % ===== Load NoiseCov file =====
        [NoiseCovMat, errMessage] = LoadNoiseCov(sStudyChannel.NoiseCov(1).FileName, GoodChannel);
        if ~isempty(errMessage)
            break;
        end

        % ===== Apply current SSP projectors =====
        [HeadModel, NoiseCovMat] = ApplySSP(ChannelMat, HeadModel, NoiseCovMat);
        
        % ===== Finalize Options struct =====
        OPTIONS = initOPTIONS.MEMpaneloptions;
        % mandatory
        OPTIONS.mandatory.DataTime                       =   DataMat.Time;
        OPTIONS.mandatory.Data                           =   DataMat.F;
        OPTIONS.mandatory.DataTypes                      =   DataTypes;
        OPTIONS.mandatory.ChannelTypes                   =   {ChannelMat.Channel.Type};
        % optional
        OPTIONS.optional.Channel                         =   {ChannelMat.Channel.Name};
        OPTIONS.optional.ChannelFlag                     =   DataMat.ChannelFlag;
        OPTIONS.optional.DataFile                        =   DataFile;
        OPTIONS.optional.HeadModelFile                   =   HeadModelFile;
        OPTIONS.optional.Comment                         =   Comment;
        % Baseline
        if ~isempty(Baseline)
            OPTIONS.optional.BaselineTime     = Baseline.BaselineTime;
            OPTIONS.optional.Baseline         = Baseline.Baseline;
            OPTIONS.optional.BaselineChannels = Baseline.BaselineChannels;
        end

        % Noise covariance
        if ~isempty(NoiseCovMat)
            OPTIONS.solver.NoiseCov =  NoiseCovMat.NoiseCov;
        end

        % ===== COMPUTE INVERSE SOLUTION =====
        bst_progress('text', 'Estimating sources...');
        bst_progress('inc', 1);

        sAtlas = segmentation_main(HeadModel, OPTIONS);

        bst_progress('text', 'Save Atlas...');
        bst_progress('inc', 1);

        sCortex = in_tess_bst(HeadModel.SurfaceFile);
        sCortex.Atlas(end+1) = sAtlas;
        bst_save(file_fullpath(HeadModel.SurfaceFile), sCortex);
    end
end

%% ===== CHECK INPUTS =====
function errMessage = CheckInputs(iStudies, iDatas, OPTIONS)
    
    errMessage = '';

    % If no MEG and no EEG selected
    if isempty(OPTIONS.DataTypes)
        errMessage = 'Please select at least one modality.';
        return;
    end

    isShared = isempty(iDatas);
    if isShared
        errMessage = 'Cannot compute shared kernels with this method.';
        return
    end

    % Get channel studies
    [~, iChanStudies] = bst_get('ChannelForStudy', unique(iStudies));
    sChanStudies = bst_get('Study', iChanStudies);
    
    % Check that there are channel files available
    if any(cellfun(@isempty, {sChanStudies.Channel}))
        errMessage = 'No channel file available.';
        return;
    end

    % Check head model
    if any(cellfun(@isempty, {sChanStudies.HeadModel}))
        errMessage = 'No head model available.';
        return;
    end

    % Check that head model is surface
    for iStudy = 1:length(sChanStudies)
        if ~strcmp(sChanStudies(iStudy).HeadModel(sChanStudies(iStudy).iHeadModel).HeadModelType, 'surface')
            errMessage = [ 'MEM only support surface headmodel.' 10];
            return;
        end
    end

    % Check noise covariance
    for i = 1:length(sChanStudies)
        if isempty(sChanStudies(i).NoiseCov) || ~isfield(sChanStudies(i).NoiseCov(1), 'FileName') || isempty(sChanStudies(i).NoiseCov(1).FileName)
            errMessage = 'No noise covariance matrix available.';
            return;
        end
    end
    
    % Check that at least one modality is available
    [AllMod, isOnlyNirs] = GetStudyModality(sChanStudies);
    if isempty(AllMod)
        % If only NIRS sensors
        if isOnlyNirs
            errMessage = ['To estimate sources for NIRS, use process:' 10 'NIRS > Sources > Compute sources' 10 'NIRSTORM plugin is required'];
        else
            errMessage = 'No valid sensor types to estimate sources: please calculate an appropriate headmodel.';
        end
        return;
    end

    % Check for raw files and mixed head model
    for iEntry = 1:length(iStudies)
        sStudy = bst_get('Study',  iStudies(iEntry));
        isRaw  = strcmpi(sStudy.Data(iDatas(iEntry)).DataType, 'raw');
        if isRaw
            errMessage = [ 'Cannot compute full results for raw files: import the files first.' 10];
            return;
        end
    end
end

%% ===== GET MODALITY COMMENT =====
function [Comment, strMethod] = GetModalityComment(OPTIONS)
    
    Modalities = OPTIONS.DataTypes;

    % Replace "MEG GRAD+MEG MAG" with "MEG ALL"
    if all(ismember({'MEG GRAD', 'MEG MAG'}, Modalities))
        Modalities = setdiff(Modalities, {'MEG GRAD', 'MEG MAG'});
        Modalities{end+1} = 'MEG ALL';
    end 
    
    if isempty(OPTIONS.Comment)
        Comment     = ['MEM : ' strjoin(Modalities, '+'), ' (Full)'];
    else
        Comment = OPTIONS.Comment;
    end

    strMethod   = file_standardize(['MEM_', strjoin(Modalities, '_')]);
end

function [AllMod, isOnlyNirs] = GetStudyModality(sChanStudies)
    % Loop through all the channel files to find the available modalities and head model types
    AllMod = {};
    for i = 1:length(sChanStudies)
        AllMod = union(AllMod, sChanStudies(i).Channel.DisplayableSensorTypes);
        if isempty(sChanStudies(i).HeadModel(sChanStudies(i).iHeadModel).MEGMethod)
            AllMod = setdiff(AllMod, {'MEG GRAD','MEG MAG','MEG'});
        end
        if isempty(sChanStudies(i).HeadModel(sChanStudies(i).iHeadModel).EEGMethod)
            AllMod = setdiff(AllMod, {'EEG'});
        end
        if isempty(sChanStudies(i).HeadModel(sChanStudies(i).iHeadModel).ECOGMethod)
            AllMod = setdiff(AllMod, {'ECOG'});
        end
        if isempty(sChanStudies(i).HeadModel(sChanStudies(i).iHeadModel).SEEGMethod)
            AllMod = setdiff(AllMod, {'SEEG'});
        end
        if isempty(sChanStudies(i).HeadModel(sChanStudies(i).iHeadModel).NIRSMethod)
            AllMod = setdiff(AllMod, {'NIRS'});
        end
    end
    
    % Check for the presence of NIRS
    isOnlyNirs = all(ismember(AllMod, {'NIRS'}));
    % Keep only MEG and EEG
    if any(ismember(AllMod, {'MEG GRAD','MEG MAG'}))
        AllMod = intersect(AllMod, {'MEG GRAD', 'MEG MAG', 'EEG', 'ECOG', 'SEEG'});
    else
        AllMod = intersect(AllMod, {'MEG', 'EEG', 'ECOG', 'SEEG'});
    end
end

function HeadModel = LoadHeadModel(HeadModelFile)

    HeadModel       = in_bst_headmodel(HeadModelFile, 1, 'Gain',  'SurfaceFile',  'HeadModelType');

    % Load vertex connectivity
    sCortex = in_tess_bst(HeadModel.SurfaceFile);
    HeadModel.vertex_connectivity = sCortex.VertConn;
end


function [NoiseCovMat, errMessage] = LoadNoiseCov(FileName, GoodChannel)
    errMessage = '';

    NoiseCovMat = load(file_fullpath(FileName));
    % Check for NaN values in the noise covariance
    if ~isempty(NoiseCovMat.NoiseCov) && (nnz(isnan(NoiseCovMat.NoiseCov(GoodChannel, GoodChannel))) > 0)
        errMessage = [ 'The noise covariance contains NaN values. Please re-calculate it after tagging correctly the bad channels in the recordings.' 10];
        return
    end

    % Check that bad channels in noise covariance are the same as bad channels in recordings
    badChNoiseCov_goodChRecs = intersect(find(and(~any(NoiseCovMat.NoiseCov,1), ~any(NoiseCovMat.NoiseCov,2)')), GoodChannel);
    if ~isempty(badChNoiseCov_goodChRecs)
        errMessage = [ 'Bad channels in noise covariance are different from bad channels in recordings.' 10 'Please re-calculate it after tagging correctly the bad channels in the recordings.' 10];
        return;
    end
end

function [HeadModel, NoiseCovMat] = ApplySSP(ChannelMat, HeadModel, NoiseCovMat)
% Apply SSP from ChannelMat to HeadModel and NoiseCovMat

    if isempty(ChannelMat.Projector)
        return
    end

    % Rebuild projector in the expanded form (I-UUt)
    Proj = process_ssp2('BuildProjector', ChannelMat.Projector, [1 2]);
    % Apply projectors
    if ~isempty(Proj)
        % Get all sensors for which the gain matrix was successfully computed
        iGainSensors = find(sum(isnan(HeadModel.Gain), 2) == 0);
        % Apply projectors to gain matrix
        HeadModel.Gain(iGainSensors,:) = Proj(iGainSensors,iGainSensors) * HeadModel.Gain(iGainSensors,:);
        % Apply SSPs on both sides of the noise covariance matrix
        NoiseCovMat.NoiseCov = Proj * NoiseCovMat.NoiseCov * Proj';
    end
end

function [Baseline] = LoadBaseline(OPTIONS)

    Baseline = [];
    if isempty(OPTIONS.MEMpaneloptions.optional.Baseline)
        return
    end

    BaselineFile = OPTIONS.MEMpaneloptions.optional.Baseline;
    BaselineChannelFile = OPTIONS.MEMpaneloptions.optional.BaselineChannels;

    if xor(ischar(BaselineFile), ischar(BaselineChannelFile))
        errMessage = 'Both Baseline and BaselineChannels should be filename';
        return
    end

    if ~isempty(BaselineFile) && ischar(BaselineFile)

        sData = in_bst_data(BaselineFile, {'Time', 'F'});
        sChannels = in_bst_channel(BaselineChannelFile);

        Baseline = struct();
        Baseline.BaselineTime = sData.Time;
        Baseline.Baseline = sData.F;
        Baseline.BaselineChannels = {sChannels.Channel.Name};

    end
end

function cleanupRoutine()
    % Hide progress bar 
    bst_progress('removeimage');
    bst_progress('stop');
end


function sAtlas = segmentation_main(HeadModel, OPTIONS)

    % Initialize options
    [OPTIONS, FLAG, verbose] = be_initialize_options(OPTIONS);
    assert(~FLAG, 'MEM: unable to initialize MEM options.')

    % ==== Check Data and Options
    [HeadModel, OPTIONS, FLAG] = be_checkio(HeadModel, OPTIONS);    
    assert(~FLAG, 'MEM: unable to compute MEM.')
        
    % Initialize obj 
    obj = struct();
    obj.VertConn = be_vertex_connectivity(HeadModel);
    [obj.hfig, obj.hfigtab] = be_create_figure(OPTIONS);

    % Channels: we retrieve the channels name and the data
    OPTIONS             = be_main_channel(HeadModel, OPTIONS);

    % Sources: we verify that all sources in the model have good leadfields
    [OPTIONS, obj]      = be_main_sources(obj, OPTIONS);
    
    % Compute segmentation
    [sAtlas, OPTIONS]   =  be_cmem_segment(obj, OPTIONS);
   
end


function [sAtlas, OPTIONS]   =  be_cmem_segment(obj, OPTIONS)

    % Remove the DC offset the data (using baseline)
    [OPTIONS]       = be_remove_dc(OPTIONS);
    
    %% ===== AVG reference ===== %% 
    % Convert to average reference (only for EEG / iEEG)
    [OPTIONS]       = be_avg_reference(OPTIONS);
    
    %% ===== Pre-process the leadfield(s) ==== %% 
    % we keep leadfields of interest; we compute svd of normalized leadfields
    [OPTIONS, obj] = be_main_leadfields(obj, OPTIONS);
    
    %% ===== pre-processing for spatial smoothing (Green mat. square) ===== %%
    % matrix W'W from the Henson paper
    [OPTIONS, obj.GreenM2] = be_spatial_priorw( OPTIONS, obj.VertConn);
    
    %% ===== Apply temporal data window  ===== %%
    % check for a time segment to be localized
    [OPTIONS] = be_apply_window(OPTIONS, []);
    
    %% ===== Normalization ==== %% 
    % we absorb units (pT, nA) in the data, leadfields; 
    % we normalize the data and the leadfields
    [OPTIONS, obj] = be_normalize_and_units(obj, OPTIONS);
    
    %% ===== Noise estimation ===== %%   
    [OPTIONS, obj] = be_main_data_preprocessing(obj, OPTIONS);
    
    %% ===== Clusterize cortical surface ===== %%
    OPTIONS.clustering.min_vertex = 10;
    [OPTIONS, obj]  = be_main_clustering(obj, OPTIONS);

    
    %% ===== Convert clustering to Atlas ===== %%
     sAtlas = cluster_to_atlas(OPTIONS.automatic.Comment, obj.iModS, obj.CLS(:, 1));
end


function sAtlas = cluster_to_atlas(atlasName, iModS, cls)

    sAtlas = db_template('Atlas');
    sAtlas.Name = atlasName;


    idCLS = unique(cls(cls > 0));
    nROI = length(idCLS);

    sAtlas.Scouts =  repmat(db_template('Scout'), 1, nROI);
    for iRoi = 1:nROI
        
        sAtlas.Scouts(iRoi).Label = sprintf('Roi_%d', iRoi);
        sAtlas.Scouts(iRoi).Vertices = iModS(cls == idCLS(iRoi));
        sAtlas.Scouts(iRoi).Seed = sAtlas.Scouts(iRoi).Vertices(1);
        sAtlas.Scouts(iRoi).Color = [0, 0 , 0];
    end
end