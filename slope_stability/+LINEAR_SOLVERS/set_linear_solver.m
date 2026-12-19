function [linear_system_solver] = set_linear_solver(varargin)
%SET_LINEAR_SOLVER Factory for iterative/direct solver configuration.
%
% Supported call signatures:
%
% Legacy (kept for compatibility):
%   set_linear_solver(agmg_folder, solver_type, tol, maxit, defl_tol, print, Q, coord, opts)
%
% Unified/default AGMG-folder form:
%   set_linear_solver(solver_type, tol, maxit, defl_tol, print, Q, coord, opts)
%
% In the unified form, agmg_folder is automatically set to 'agmg'.
%
% Additional optional BoomerAMG inputs:
%   coord          - nodal coordinates (2/3 x n) for automatic component
%                    mapping. For 3D, elasticity near-null-space vectors
%                    are also built automatically.
%   boomeramg_opts - struct forwarded to hypre_boomeramg_setup.
%                    Optional local-only fields:
%                      instance_id       - persistent HYPRE instance id
%                      null_space        - explicit near-null-space basis
%                      center_coordinates - center coords for rotation modes

[agmg_folder, solver_type, linear_solver_tolerance, linear_solver_maxit, ...
    deflation_basis_tolerance, linear_solver_printing, Q, coord, boomeramg_opts] = ...
    local_parse_set_linear_solver_args(varargin{:});
agmg_folder = local_resolve_agmg_folder(agmg_folder);

if ~isstruct(boomeramg_opts)
    error('boomeramg_opts must be a struct or empty.');
end

solver_type = upper(local_to_char(solver_type));
is_agmg_present = LINEAR_SOLVERS.check_agmg_present(agmg_folder);

if strcmp(solver_type, 'DFGMRES_AGMG') && is_agmg_present == 0
    % Prefer the other algebraic multigrid if its MEX binding is built:
    % incomplete Cholesky can break down or stall on large 3D problems.
    if LINEAR_SOLVERS.is_hypre_mex_available()
        warning('AGMG not found. Switching to DFGMRES_HYPRE_BOOMERAMG.');
        solver_type = 'DFGMRES_HYPRE_BOOMERAMG';
    else
        warning(['AGMG not found. Switching to DFGMRES_ICHOL. ', ...
            'For 3D problems build HYPRE BoomerAMG (./bootstrap_all.sh).']);
        solver_type = 'DFGMRES_ICHOL';
    end
end

switch solver_type
    case 'DIRECT'
        linear_system_solver = LINEAR_SOLVERS.DIRECT_BACKSLASH();

    case 'DFGMRES_ICHOL'
        preconditioner_builder = @(A) LINEAR_SOLVERS.diag_prec_ICHOL(A, Q);
        linear_system_solver = LINEAR_SOLVERS.DFGMRES(preconditioner_builder, ...
            linear_solver_tolerance, linear_solver_maxit, ...
            deflation_basis_tolerance, linear_solver_printing);

    case 'DFGMRES_AGMG'
        preconditioner_builder = @(A) LINEAR_SOLVERS.diag_prec_AGMG(A, Q);
        linear_system_solver = LINEAR_SOLVERS.DFGMRES(preconditioner_builder, ...
            linear_solver_tolerance, linear_solver_maxit, ...
            deflation_basis_tolerance, linear_solver_printing);

    case {'DFGMRES_HYPRE_BOOMERAMG', 'DFGMRES_BOOMERAMG', 'BOOMERAMG', 'HYPRE_BOOMERAMG'}
        [preconditioner_builder, prec_init, prec_update, prec_apply] = ...
            local_build_boomer_builder(Q, coord, boomeramg_opts);
        linear_system_solver = LINEAR_SOLVERS.DFGMRES(preconditioner_builder, ...
            linear_solver_tolerance, linear_solver_maxit, ...
            deflation_basis_tolerance, linear_solver_printing);
        linear_system_solver.preconditioner_initializator = prec_init;
        linear_system_solver.preconditioner_updater = prec_update;
        linear_system_solver.preconditioner_apply_handle = prec_apply;

    otherwise
        error('Bad choice of solver type: %s', char(solver_type));
end

end

function [agmg_folder, solver_type, linear_solver_tolerance, linear_solver_maxit, ...
    deflation_basis_tolerance, linear_solver_printing, Q, coord, boomeramg_opts] = ...
    local_parse_set_linear_solver_args(varargin)

if nargin < 6
    error(['set_linear_solver: expected at least 6 inputs. ', ...
        'Use either legacy or unified signature.']);
end

if local_is_solver_type_token(varargin{1})
    agmg_folder = 'agmg';
    offset = 0;
else
    agmg_folder = varargin{1};
    offset = 1;
end

solver_type = varargin{1 + offset};
linear_solver_tolerance = varargin{2 + offset};
linear_solver_maxit = varargin{3 + offset};
deflation_basis_tolerance = varargin{4 + offset};
linear_solver_printing = varargin{5 + offset};

if nargin >= 6 + offset
    Q = varargin{6 + offset};
else
    Q = [];
end
if nargin >= 7 + offset
    coord = varargin{7 + offset};
else
    coord = [];
end
if nargin >= 8 + offset && ~isempty(varargin{8 + offset})
    boomeramg_opts = varargin{8 + offset};
else
    boomeramg_opts = struct();
end

end

function tf = local_is_solver_type_token(value_in)
token = upper(strtrim(local_to_char(value_in)));
tf = ismember(token, {'DIRECT', 'DFGMRES_ICHOL', 'DFGMRES_AGMG', ...
    'DFGMRES_HYPRE_BOOMERAMG', 'DFGMRES_BOOMERAMG', ...
    'BOOMERAMG', 'HYPRE_BOOMERAMG'});
end

function agmg_folder_out = local_resolve_agmg_folder(agmg_folder_in)
agmg_folder_out = agmg_folder_in;
if isempty(agmg_folder_out)
    agmg_folder_out = 'agmg';
end

agmg_char = local_to_char(agmg_folder_out);
if exist(agmg_char, 'dir')
    agmg_folder_out = agmg_char;
    return;
end

if strcmpi(agmg_char, 'agmg')
    this_dir = fileparts(mfilename('fullpath'));
    repo_local_agmg = fullfile(fileparts(this_dir), 'agmg');
    if exist(repo_local_agmg, 'dir')
        agmg_folder_out = repo_local_agmg;
        return;
    end
end

agmg_folder_out = agmg_char;
end

function [preconditioner_builder, prec_init, prec_update, prec_apply] = local_build_boomer_builder(Q, coord, opts_in)

if ~LINEAR_SOLVERS.is_hypre_mex_available()
    this_dir = fileparts(mfilename('fullpath'));
    if isfile(fullfile(this_dir, 'build_hypre_boomeramg_mex.m'))
        LINEAR_SOLVERS.build_hypre_boomeramg_mex();
    else
        error(['hypre_boomeramg_mex is not built and ', ...
            'LINEAR_SOLVERS.build_hypre_boomeramg_mex is not available.']);
    end
end

opts = opts_in;
instance_id = local_make_instance_id();
if isfield(opts, 'instance_id')
    instance_id = local_to_char(opts.instance_id);
    opts = rmfield(opts, 'instance_id');
end

null_space = [];
if isfield(opts, 'null_space')
    null_space = opts.null_space;
    opts = rmfield(opts, 'null_space');
end

center_coordinates = true;
if isfield(opts, 'center_coordinates')
    center_coordinates = logical(opts.center_coordinates);
    opts = rmfield(opts, 'center_coordinates');
end

auto_dof_func = [];
is_scalar = ~isempty(Q) && (size(Q, 1) == 1);
if is_scalar
    % Scalar problem (e.g. seepage): no near-null-space, no component
    % mapping.  Use classical-AMG defaults suitable for scalar diffusion.
    if ~isfield(opts, 'nodal'),           opts.nodal = 0;            end
    if ~isfield(opts, 'num_functions'),   opts.num_functions = 1;    end
    if ~isfield(opts, 'interp_type'),     opts.interp_type = 6;     end
    if ~isfield(opts, 'coarsen_type'),    opts.coarsen_type = 10;   end
    if ~isfield(opts, 'strong_threshold'),opts.strong_threshold=0.25;end
elseif ~isempty(coord) && ~isempty(Q) && isequal(size(Q), size(coord)) && ...
        any(size(coord, 1) == [2, 3])
    n_components = size(coord, 1);

    % Build 3D rigid-body near-null-space automatically for elasticity.
    if n_components == 3 && isempty(null_space)
        null_space = LINEAR_SOLVERS.near_null_space_elasticity_3D(coord, Q, center_coordinates);
    end

    q_idx = find(Q(:));
    auto_dof_func = mod(q_idx - 1, n_components);

    if ~isfield(opts, 'num_functions')
        opts.num_functions = n_components;
    end
    if ~isfield(opts, 'dof_func')
        opts.dof_func = auto_dof_func(:);
    end
elseif ~isempty(coord) && isempty(null_space)
    warning(['BoomerAMG: coord/Q size mismatch, skipping automatic ', ...
        'component mapping and near-null-space construction.']);
end

if ~isfield(opts, 'print_level')
    opts.print_level = 0;
end
if ~isfield(opts, 'use_as_preconditioner')
    opts.use_as_preconditioner = true;
end

preconditioner_builder = @(A) local_build_boomer_prec(A, null_space, opts, auto_dof_func, instance_id);

% IJV pattern-reuse closures
prec_init   = @(I, J, V, n) local_init_boomer_ijv(I, J, V, n, null_space, opts, instance_id);
prec_update = @(V) LINEAR_SOLVERS.hypre_boomeramg_update_values(V, instance_id);
prec_apply  = @(x) LINEAR_SOLVERS.hypre_boomeramg_apply(x, instance_id);

end

function prec_handle = local_init_boomer_ijv(I, J, V, n, null_space_template, opts_template, instance_id)
%LOCAL_INIT_BOOMER_IJV  First-time setup of BoomerAMG from COO triplets.

opts = opts_template;
null_space = [];
if ~isempty(null_space_template)
    if size(null_space_template, 1) == n
        null_space = null_space_template;
    end
end
if ~isfield(opts, 'dof_func') && isfield(opts, '__auto_dof_func') && numel(opts.__auto_dof_func) == n
    opts.dof_func = opts.__auto_dof_func(:);
end
LINEAR_SOLVERS.hypre_boomeramg_setup_ijv(I, J, V, n, null_space, opts, instance_id);
prec_handle = @(x) LINEAR_SOLVERS.hypre_boomeramg_apply(x, instance_id);

end

function M = local_build_boomer_prec(A, null_space_template, opts_template, auto_dof_func, instance_id)

opts = opts_template;
n = size(A, 1);

null_space = [];
if ~isempty(null_space_template)
    if size(null_space_template, 1) == n
        null_space = null_space_template;
    else
        warning(['BoomerAMG: provided near-null-space size does not match matrix ', ...
            'dimension, ignoring near-null-space for this setup.']);
    end
end

if ~isfield(opts, 'dof_func') && ~isempty(auto_dof_func) && numel(auto_dof_func) == n
    opts.dof_func = auto_dof_func(:);
end

M = LINEAR_SOLVERS.diag_prec_HYPRE_BOOMERAMG(A, null_space, opts, instance_id);

end

function instance_id = local_make_instance_id()
[~, token] = fileparts(tempname);
instance_id = ['hypre_boomeramg_' token];
end

function value_char = local_to_char(value_in)
if ischar(value_in)
    value_char = value_in;
elseif isnumeric(value_in) || islogical(value_in)
    value_char = num2str(value_in);
elseif iscell(value_in) && numel(value_in) == 1 && ischar(value_in{1})
    value_char = value_in{1};
else
    value_char = char(value_in);
end
value_char = value_char(:).';
end
