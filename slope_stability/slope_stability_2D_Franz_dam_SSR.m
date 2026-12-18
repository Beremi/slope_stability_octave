% Auto-generated from slope_stability_2D_Franz_dam_SSR.ipynb.

% Update the notebook first, then re-run scripts/sync_notebooks_to_m.py.

%% Stability of a high heterogeneous embankment dam via the SSR methods

%% Notes Before Running
% - Activate local environment: `source setup/activate_optimized_octave.sh`
% - Activate Jupyter venv: `source .venv/bin/activate`
% - In Jupyter, select kernel **Octave (local-rsb)**

close all; clearvars; clc;
%plot -f png -r 600
pkg load sparsersb;

try
    graphics_toolkit('qt');
catch
    graphics_toolkit('gnuplot');
end
set(0, 'defaultfigurevisible', 'off');

fprintf('Working directory: %s\n', pwd);
fprintf('Graphics toolkit: %s\n', graphics_toolkit());

%% Stability of a high heterogeneous embankment dam via the SSR methods

% =========================================================================
%
%  This program solves a 2D slope stability problem by the modified shear
%  strength reduction (SSR) method described in (Sysala et al., CAS 2025).
%  The Mohr-Coulomb yield criterion, 3 Davis approaches (denoted by A, B, C),
%  standard finite elements (P1, P2 or P4 elements) and meshes
%  with different densities are considered. For P2 elements, the 7-point
%  Gauss quadrature is used. To find the safety factor of the SSR method,
%  two continuation techniques are available: direct and indirect. A
%  bechmark problem on a high heterogeneous embankment dam with unconfined
%  seepage is considered, see (Sysala et al., CAS 2023).
%
% ======================================================================
%

%% The main input data

% elem_type - type of finite elements; available choices: 'P1', 'P2', 'P4'
elem_type='P2';

% Davis_type - choice of Davis' approach; available choices: 'A','B','C'
Davis_type='B';

% Mechanical parameters for each subdomain. In the following table, we
% specify in each column the following material parameters, respectively:
% [c0, phi, psi, young, poisson, gamma_sat, gamma_unsat], where
%    c0 ... Cohesion (c)
%    phi ... Friction angle (phi in degrees)
%    psi ... Dilatancy angle (psi in degrees)
%    young ... Young's modulus (E)
%    poisson ...  Poisson's ratio (nu)
%    gamma_sat ...   Specific weight - saturated (gamma_sat in kN/m^3)
%    gamma_unsat ... Specific weight - unsaturated (gamma_unsat in kN/m^3)
% If gamma_sat and gamma_unsat are not distinguished, use the same values
% for these parameters. Each row of the table represents one subdomain. If
% a homogeneous body is considered, only one row is prescribed.
mat_props = ...
    [50.0, 42.00, 42.00, 16000, 0.4, 27.0, 27.0;  % Subdomain 1 - Zone X
    0.5, 41.00,  0.00, 16000, 0.4, 22.0, 22.0;  % Subdomain 2 - Zone RF
    0.5, 40.00,  0.00, 16000, 0.4, 23.0, 23.0;  % Subdomain 3 - Zone C2
    0.0, 38.00,  0.00, 16000, 0.4, 23.0, 23.0;  % Subdomain 4 - Zone B
    10.0, 25.00,  0.00, 16000, 0.4, 22.0, 22.0;  % Subdomain 5 - Zone A
    0.5, 41.00,  0.00, 16000, 0.4, 22.0, 22.0;  % Subdomain 6 - Zone RF
    75.0, 42.00, 42.00, 16000, 0.4, 27.0, 27.0;  % Subdomain 7 - Zone E
    0.0, 38.00,  0.00, 16000, 0.4, 23.0, 23.0;  % Subdomain 8 - Zone B
    0.5, 41.00,  0.00, 16000, 0.4, 23.0, 23.0;  % Subdomain 9 - Zone C1
    0.5, 41.00,  0.00, 16000, 0.4, 21.0, 21.0]; % Subdomain 10 - Zone D

%  Hydraulic conductivity for each subdomain [m/s]
k = [1.0e-5   % Subdomain 1 - Zone X
    1.0e-4   % Subdomain 2 - Zone RF
    5.0e-5   % Subdomain 3 - Zone C2
    5.0e-6   % Subdomain 4 - Zone B
    1.0e-9   % Subdomain 5 - Zone A
    1.0e-4   % Subdomain 6 - Zone RF
    2.0e-9   % Subdomain 7 - Zone E
    5.0e-6   % Subdomain 8 - Zone B
    5.0e-5   % Subdomain 9 - Zone C1
    5.0e-4]; % Subdomain 10 - Zone D

%% Data from the reference element

% quadrature points and weights for volume integration
[Xi, WF] = ASSEMBLY.quadrature_volume_2D(elem_type);
% local basis functions and their derivatives
[HatP,DHatP1,DHatP2] = ASSEMBLY.local_basis_volume_2D(elem_type, Xi);

%% Creation/loading of the finite element mesh

% Available Franz_dam mesh family in meshes/Franz_dam/ (nodes / elements):
%   P1:  2565 / 4920
%   P2: 10049 / 4920
[coord, elem, Q, material_identifier, surf] = MESH.load_mesh_Franz_dam(elem_type, 'meshes/Franz_dam/');

% Uncomment to reduce matrix bandwidth via Reverse Cuthill-McKee node reordering:
% [coord, elem, surf, Q] = MESH.reorder_mesh(coord, elem, surf, Q);

% number of nodes, elements and integration points + print
n_n=size(coord,2);
n_unknown=length(coord(Q)); % number of unknowns
n_e=size(elem,2);           % number of elements
n_q=length(WF);             % number of quadratic points
n_int = n_e*n_q ;           % total number of integrations points
%
fprintf('\n');
fprintf('Mesh data:');
fprintf('  number of nodes =%d ',n_n);
fprintf('  number of unknowns =%d ',n_unknown);
fprintf('  number of elements =%d ',n_e);
fprintf('  number of integration points =%d ',n_int);
fprintf('\n');

%% Computation of porous water pressure

% Hydraulic conductivity ateach integration point
conduct0=SEEPAGE.heter_conduct(material_identifier,n_q,k);

% specific weight of water in kPa
grho=9.81;

% Dirichlet boundary conditions for pressure (problem dependent)
Q_D=(coord(2,surf(1,:))+coord(2,surf(2,:)))/2>=-400+1e-1;
Q_w=true(1,n_n);
Q_w(unique(surf(:,Q_D)))=0;

% Nonhomogeneous part of the pressure (problem dependent)
x1=-82.5; y1=-50;
x2=172.5; y2=-112;
pw_D=zeros(1,n_n);
part1=(coord(1,:)<x1+1e-9)&(coord(2,:)<y1);
part2=(coord(1,:)>=x1+1e-9)&(coord(1,:)<x2+1e-9)&(coord(2,:)<((y2-y1)/(x2-x1))*(coord(1,:)-x1)+y1);
part3=(coord(1,:)>=x2+1e-9)&(coord(2,:)<y2);
pw_D(part1)=grho*(y1-coord(2,part1));
pw_D(part2)=grho*(((y2-y1)/(x2-x1))*(coord(1,part2)-x1)+y1-coord(2,part2));
pw_D(part3)=grho*(y2-coord(2,part3));

% Linear solver for the seepage Newton iterations (scalar pressure problem),
% set explicitly as in the 3D seepage drivers. 'DIRECT' (sparse backslash)
% is the upstream MATLAB behaviour and needs no HYPRE build; for large meshes
% 'DFGMRES_HYPRE_BOOMERAMG' can be used instead.
seepage_solver_type = 'DIRECT';
seepage_linear_solver_tolerance = 1e-8;
seepage_linear_solver_maxit = 400;
seepage_deflation_basis_tolerance = 1e-8;
seepage_linear_solver_printing = 0;
seepage_boomeramg_opts = struct('threads', 16, 'print_level', 0, ...
    'use_as_preconditioner', true);
seepage_solver = LINEAR_SOLVERS.set_linear_solver(seepage_solver_type, ...
    seepage_linear_solver_tolerance, seepage_linear_solver_maxit, ...
    seepage_deflation_basis_tolerance, seepage_linear_solver_printing, ...
    Q_w, [], seepage_boomeramg_opts);

% Computation on the pore pressure and its gradient
[pw, grad_p, mater_sat]=SEEPAGE.seepage_problem_2D...
    (coord,elem,Q_w,pw_D,grho,conduct0,HatP,DHatP1,DHatP2,WF,seepage_solver);
if ~isempty(strfind(upper(seepage_solver_type), 'BOOMERAMG'))
    LINEAR_SOLVERS.hypre_boomeramg_clear();
end

% Saturation - a prescribed logical array indicating integration points
%              where the body is saturated. If gamma_sat and gamma_unsat
%              are the same, set saturation=true(1,n_int). Otherwise,
%              this logical array is derived from the phreatic surface.
mater_sat_ext=repmat(mater_sat,n_q,1);
saturation=mater_sat_ext(:);

%% Mechanical material Parameters at Integration Points

% Fields with prescribed material properties
fields = {'c0',      ... % Cohesion (c)
    'phi',     ... % Friction angle (phi in degrees)
    'psi',     ... % Dilatancy angle (psi in degrees)
    'young',   ... % Young's modulus (E)
    'poisson', ... % Poisson's ratio (nu)
    'gamma_sat', ... % Specific weight - saturated (gamma_sat in kN/m^3)
    'gamma_unsat'};  % Specific weight - unsaturated (gamma_unsat in kN/m^3)

% Convert properties to structured format.
materials = cellfun(@(x) cell2struct(num2cell(x), fields, 2), num2cell(mat_props, 2), 'UniformOutput', false);

% Material parameters at integration points.
[c0, phi, psi, shear, bulk, lame, gamma] = ...
    ASSEMBLY.heterogenous_materials(material_identifier, saturation, n_q, materials);

%% Assembling for mechanics

% Assembling of the elastic stiffness matrix
[K_elast,B,WEIGHT,DPhi1_out,DPhi2_out]=ASSEMBLY.elastic_stiffness_matrix_2D(elem,coord,...
    DHatP1,DHatP2,WF,shear,lame);

% volume forces at integration points, size(f_V_int)=(2,n_int)
% grad_p=zeros(2,n_int);
f_V_int = [-grad_p(1,:);-grad_p(2,:)-gamma] ;
% vector of volume forces
f_V=ASSEMBLY.vector_volume_2D(elem,coord,f_V_int,HatP,WEIGHT);

%% Input parameters for the continuation methods

lambda_init = 0.7;              % Initial lower bound of lambda
d_lambda_init = 0.05;            % Initial increment of lambda
d_lambda_min = 1e-5;            % Minimal increment of lambda
d_lambda_diff_scaled_min = 0.01;% Minimal rate of increment of lambda
omega_max_stop = 1e10;           % Maximum omega, then stop
step_max = 100;                 % Maximum number of continuation steps

%% Input parameters for Newton's solvers

it_newt_max = 30;               % Number of Newton's iterations
it_damp_max = 10;               % Number of iterations within line search
tol = 1e-5;                     % Relative tolerance for Newton's solvers
r_min = 1e-4;                   % Basic minimal regularization of the stiffness matrix

%% Defining linear solver

% agmg folder is baked into LINEAR_SOLVERS.set_linear_solver
solver_type = 'DFGMRES_HYPRE_BOOMERAMG'; % Type of solver: "DIRECT", "DFGMRES_ICHOL", "DFGMRES_AGMG", "DFGMRES_HYPRE_BOOMERAMG"

linear_solver_tolerance = 1e-1;
linear_solver_maxit = 100;
deflation_basis_tolerance = 1e-3;
linear_solver_printing = 0;

% Optional BoomerAMG options (used when solver_type contains BOOMERAMG).
boomeramg_opts = struct('threads', 16, 'print_level', 0, ...
    'use_as_preconditioner', true);

[linear_system_solver] = LINEAR_SOLVERS.set_linear_solver(solver_type, ...
    linear_solver_tolerance, linear_solver_maxit, deflation_basis_tolerance, linear_solver_printing, Q, coord, boomeramg_opts);

%% Constitutive problem and matrix builder

dim = 2;
n_strain = dim * (dim + 1) / 2;
constitutive_matrix_builder = CONSTITUTIVE_PROBLEM.CONSTITUTIVE(B, c0, phi, psi, Davis_type, shear, bulk, lame, WEIGHT, n_strain, n_int, dim);
% Enable element-level tangent assembly path for 2D B*D*B values.
constitutive_matrix_builder.set_element_data(elem, DPhi1_out, DPhi2_out);
disp(['2D element-level tangent mex enabled = ' , num2str(constitutive_matrix_builder.elem_use_mex)]);
disp(['2D constitutive mex enabled = ' , num2str(constitutive_matrix_builder.use_2D_mex)]);


%--------------------------------------------------------------------------

%% Profiler Setup

profiler = PROFILING.Profiler();
constitutive_matrix_builder.profiler = profiler;
linear_system_solver.profiler = profiler;

%% Computation of the factor of safety for the SSR method

direct_on = 1; % Use direct continuation method.
indirect_on = 1; % Use indirect continuation method.

if direct_on  % Direct continuation method.
    fprintf('\n Direct continuation method\n');
    tic;
    [U2, lambda_hist2, omega_hist2, Umax_hist2] = CONTINUATION.SSR_direct_continuation(...
        lambda_init, d_lambda_init, d_lambda_min, d_lambda_diff_scaled_min, step_max, ...
        it_newt_max, it_damp_max, tol, r_min, K_elast, Q, f_V, ...
        constitutive_matrix_builder, linear_system_solver.copy());
    time_run = toc;
    fprintf("Running_time = %f \n", time_run);
end

if indirect_on     % Indirect continuation method.
    fprintf('\n Indirect continuation method\n');
    tic;
    [U3, lambda_hist3, omega_hist3, Umax_hist3] = CONTINUATION.SSR_indirect_continuation(...
        lambda_init, d_lambda_init, d_lambda_min, d_lambda_diff_scaled_min, step_max, ...
        omega_max_stop, it_newt_max, it_damp_max, tol, r_min, K_elast, Q, f_V, ...
        constitutive_matrix_builder, linear_system_solver.copy());
    time_run = toc;
    fprintf("Running_time = %f \n", time_run);
end

if ~isempty(strfind(upper(char(solver_type)), 'BOOMERAMG'))
    LINEAR_SOLVERS.hypre_boomeramg_clear();
end

%% Profiler Summary

if exist('profiler', 'var')
    profiler.print_summary();
end

%% Unified Postprocessing via SolutionPlotter

plotter = VIZ.SolutionPlotter(coord, elem, [], B, [], 'comsol');

if exist('material_identifier', 'var')
    plotter.set_material_identifier(material_identifier);
end
if exist('mater_sat', 'var')
    plotter.set_element_saturation(mater_sat);
end
if exist('pw', 'var')
    plotter.set_pore_pressure(pw);
end

if exist('U2', 'var') && exist('lambda_hist2', 'var') && exist('omega_hist2', 'var')
    if exist('Umax_hist2', 'var')
        Umax2 = Umax_hist2;
    else
        Umax2 = [];
    end
    plotter.add_solution('direct', U2, lambda_hist2, omega_hist2, Umax2, struct( ...
        'title', 'Direct continuation method', ...
        'xlabel', 'Control variable - $\omega$', ...
        'ylabel', 'strength reduction factor - $\lambda$', ...
        'marker', '-o'));
end

if exist('U3', 'var') && exist('lambda_hist3', 'var') && exist('omega_hist3', 'var')
    if exist('Umax_hist3', 'var')
        Umax3 = Umax_hist3;
    else
        Umax3 = [];
    end
    plotter.add_solution('indirect', U3, lambda_hist3, omega_hist3, Umax3, struct( ...
        'title', 'Indirect continuation method', ...
        'xlabel', 'Control variable - $\omega$', ...
        'ylabel', 'strength reduction factor - $\lambda$', ...
        'marker', '-o'));
end

if exist('U', 'var') && exist('t_hist', 'var') && exist('omega_hist', 'var')
    if exist('U_max_hist', 'var')
        UmaxLL = U_max_hist;
    else
        UmaxLL = [];
    end
    plotter.add_solution('indirect_LL', U, t_hist, omega_hist, UmaxLL, struct( ...
        'title', 'Indirect continuation method for the LL method', ...
        'xlabel', 'Control variable - $\omega$', ...
        'ylabel', 'Load factor - $t$', ...
        'marker', '-o'));
end

if plotter.n_solutions > 0
    plotter.plot_deviatoric_strain();
    plotter.plot_displacements();
    plotter.plot_convergence();
end

if exist('pw', 'var')
    plotter.plot_pore_pressure();
end
if exist('material_identifier', 'var')
    plotter.plot_material_map();
end
if exist('mater_sat', 'var')
    plotter.plot_saturation();
end
