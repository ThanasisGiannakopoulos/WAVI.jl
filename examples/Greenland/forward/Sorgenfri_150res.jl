using WAVI, MAT, FileIO, Printf, NCDatasets

function main()

    path = "/home/tgia02/repos/WAVIConstructor.jl/examples/outputs/Greenland_Sorgenfri_2022_150.0m_min_thick10.0_ISMIP7_prep_merge_test_thanasis_dev_MPI"

    input = NCDataset(path*"/wavi_input.nc")

    #Grid and boundary conditions
    nx = length(input["x"])
    ny = length(input["y"])
    nσ = 26
    dx = abs(input["x"][2] - input["x"][1])
    dy = abs(input["y"][2] - input["y"][1])
    x0 = input["x"][1] - dx/2
    y0 = input["y"][1] - dy/2

    static_basepath = path
    inversion_output_path = "/home/tgia02/repos/WAVI.jl/examples/Greenland/inversion/output/Sorgenfri_2022_150res_min_thick10_βpower0.1_Bpower_shelf0.1_Bpower_grounded0.05_ISMIP7_prep_merge_test_thanasis_dev_MPI/"
    relaxation_output_path = "/home/tgia02/repos/WAVI.jl/examples/Greenland/relaxation/output/Sorgenfri_2022_150res_min_thick10_glen_b_damage_false_instant_healing_false_ISMIP7_prep_merge_test_thanasis_dev_MPI/"

    # ============================================================================
    # Load static fields (these don't change during inversion)
    # ============================================================================
    hm=Array{Float64}(undef,nx,ny);
    read!(joinpath(static_basepath, "h_mask.bin"),hm);
    hm = map.(Bool, round.(Int, hm));

    u_iszero=Array{Float64}(undef,nx+1,ny);
    read!(joinpath(static_basepath, "u_iszero.bin"),u_iszero);
    u_iszero = map.(Bool, round.(Int, u_iszero));

    v_iszero=Array{Float64}(undef,nx,ny+1);
    read!(joinpath(static_basepath,"v_iszero.bin"),v_iszero);
    v_iszero = map.(Bool, round.(Int, v_iszero));

    sigma_grid=Array{Float64}(undef,nσ);
    read!(joinpath(static_basepath,"sigma_grid.bin"),sigma_grid);
    
    quadrature_weights = 0.5*[ sigma_grid[2] .- sigma_grid[1] ; sigma_grid[3:end] .- sigma_grid[1:end-2] ; sigma_grid[end] .- sigma_grid[end-1] ]

    bed=Array{Float64}(undef,nx,ny);
    read!(joinpath(static_basepath, "bed.bin"),bed);

    temp=Array{Float64}(undef,nx,ny,nσ);
    read!(joinpath(static_basepath, "temps.bin"),temp);

    # ============================================================================
    # Create grid (after loading masks and sigma_grid)
    # ============================================================================
    grid = Grid(nx = nx,
                ny = ny,
                nσ = nσ,
                x0 = x0,
                y0 = y0,
                dx = dx,
                dy = dy,
                h_mask = hm,
                u_iszero = u_iszero,
                v_iszero = v_iszero,
                σ = sigma_grid)

    # ============================================================================
    # Load evolved fields from inversion .mat output
    # ============================================================================

    # Load from inversion
    inversion_iteration = 2 
    relaxation_iteration = 10
    # Construct filename for the inversion iteration (format: outfile0000000025.mat)
    mat_filename = @sprintf("outfile%010d.mat", inversion_iteration)
    mat_filepath = joinpath(inversion_output_path, mat_filename)

    if !isfile(mat_filepath)
        error("Inversion output file not found: $mat_filepath")
    end

    println("Loading inversion output from: $mat_filepath")
    mat_data = matread(mat_filepath) #load(mat_filepath)  # Loads a dictionary of arrays

    # Extract evolved fields from .mat file
    # Note: Field names in .mat file match the output names from your inversion driver
    h = mat_data["h"]  # Thickness (nx, ny)
    u = mat_data["u"]  # U velocity (nx+1, ny) 
    v = mat_data["v"]  # V velocity (nx, ny+1)
    #beta = mat_data["beta"]  # Beta field (nx, ny)
    #grounded_fraction = mat_data["grounded_fraction"];  # Grounded fraction (nx, ny)
    
    # load damage and viscocity from checkpoint .jld2
    # checkpoint_file = load(inversion_output_path*"PChkpt_0000000025.jld2")
    # fields_3d = checkpoint_file["inversion_simulation"].model.fields.g3d
    # viscosity = fields_3d.η
    viscosity = mat_data["eta"]#fields_3d.η
    preBfactor = mat_data["preBfactor_2d"] #fields_3d.preBfactor

    # # load viscocity and preBfactor from checkpoint .jld2
    # checkpoint_file = load(inversion_output_path*"PChkpt_0000000025.jld2")
    # fields_3d = checkpoint_file["inversion_simulation"].model.fields.g3d
    # viscosity = fields_3d.η
    # preBfactor = fields_3d.preBfactor

    # load from damage relaxation
    relaxation_mat_filename = @sprintf("outfile%010d.mat", relaxation_iteration)
    relaxation_mat_filepath = joinpath(relaxation_output_path, relaxation_mat_filename)

    if !isfile(relaxation_mat_filepath)
        error("Relaxation output file not found: $relaxation_mat_filepath")
    end
    
    println("Loading relaxation output from: $relaxation_mat_filepath")
    relaxation_mat_data = matread(relaxation_mat_filepath) #load(mat_filepath)  # Loads a dictionary of arrays
    damage = relaxation_mat_data["damage"]; # 3d
    damage_depth_avg = 0.0*similar(preBfactor) #2d
    for i in 1:nσ
        damage_depth_avg += quadrature_weights[i]*damage[:,:,i]
    end
    # (1-damage)*preBfactor_new = preBfactor_old; solve for new; to be used in glen_b with both preBfactor and damage, in forward run
    preBfactor = preBfactor ./ (1.0 .- damage_depth_avg) #2d
    history = relaxation_mat_data["history"]; #3d

    # # Default WAVI parameter values (if not specified in your inversion)
    # density_ice = 918.0  # Default from WAVI
    # density_ocean = 1028.0  # Default from WAVI
    # sea_level_wrt_geoid = 0.0  # Default from WAVI

    # # bed_speed = checkpoint_file["inversion_simulation"].model.fields.gh.bed_speed#mat_data["bed_speed"]
    # # haf = checkpoint_file["inversion_simulation"].model.fields.gh.haf #mat_data["haf"]
    # bed_speed = mat_data["bed_speed"]
    # haf = mat_data["haf"]
    # println("Loaded bed_speed and haf from .jld2 file")

    # # Create mask (same as h_mask)
    # # mask is a boolean array (nx, ny) where true = ice exists, false = no ice
    # mask = hm

    # ============================================================================
    # Build model
    # ============================================================================

    #Initial conditions from inversion output

    initial_conditions = InitialConditions(
        initial_thickness = h,
        initial_viscosity = viscosity,
        initial_temperature = temp,
        initial_damage = damage,
        initial_u_veloc = u,
        initial_v_veloc = v,
        initial_preBfactor = preBfactor,
        initial_strain_history = history
    )

    # Accumulation rate (static, from original setup)
    accumulation_rate=Array{Float64}(undef,nx,ny);
    read!(joinpath(static_basepath, "accumulation_data.bin"),accumulation_rate);
    #accumulation_rate.=ntoh.(accumulation_rate);

    # For relaxation runs, we do not evolve shelves
    evolveShelves = true
    # NEW: if false, glen_b has preBfactor from g3d, else it has preBfactor and damage (phase-field)
    glen_b_damage = true
    # when false, there is no phase field history save
    instant_healing = false

    params = Params(accumulation_rate = accumulation_rate,
                    #weertman_c = weertman_c,
                    evolveShelves = evolveShelves,
                    glen_b_damage = glen_b_damage,
                    instant_healing = instant_healing)

    #solver parameters
    solver_params = SolverParams(maxiter_picard=5)

    #parallel_spec = SharedMemorySpec(ngridsx = 2, ngridsy=4, overlap=1, niterations=1)

    model = Model(grid = grid, 
                bed_elevation = bed, 
                initial_conditions = initial_conditions, 
                params=params, 
                #parallel_spec = parallel_spec,
                solver_params = solver_params,
                fracture = DruckerPragerPhaseField(),
                #   sliding_law = WeertmanSlidingLaw(),
                #   basal_hydrology = NoHydrology(),
                #   thermo_dynamics = NoThermoDynamics(),
                #   verbose = true
                #shelf_melt_rate = QuadraticMeltRate(),  # Commented out - no melt for relaxation
                #thermo_dynamics = QuadraticTemperatureApproximation(),
    )

    #
    #timestepping parameters
    niter0 = 0
    step_thickness = true
    dt = 0.0125/365.25#1.0/365.25
    end_time = 0.1/365.25 #20.
    chkpt_freq = 5.0/365.25#10.
    pchkpt_freq = 5.0/365.25

    timestepping_params = TimesteppingParams(
        niter0 = niter0,
        dt = dt,
        ntimesteps_velocity_update = 4,#0.05/365.25,
        end_time = end_time,
        chkpt_freq = chkpt_freq,
        pchkpt_freq = pchkpt_freq,
        step_thickness = step_thickness,
        verbose = true)

    #output parameters
    # Include all fields needed for forward runs, matching inversion outputs
    outputs = (h = "global_fields.gh.h",
            u = "global_fields.gu.u",                    # U-grid velocity (for initial_u_veloc)
            uh = "global_fields.gh.u",                   # H-grid u velocity (depth-averaged)
            v = "global_fields.gv.v",                    # V-grid velocity (for initial_v_veloc)
            vh = "global_fields.gh.v",                   # H-grid v velocity (depth-averaged)
            grounded_fraction = "global_fields.gh.grounded_fraction",
            beta = "global_fields.gh.β",                 # For calculating weertman_c
            preBfactor = "global_fields.g3d.preBfactor",
            damage = "global_fields.g3d.Φ",              # 3D damage field
            eta_av = "global_fields.gh.ηav",             # Depth-averaged viscosity
            eta = "global_fields.g3d.η",                 # Full 3D viscosity (for initial_viscosity)
            bed_speed = "global_fields.gh.bed_speed",    # Needed for weertman_c calculation
            haf = "global_fields.gh.haf",                # Height above flotation, needed for weertman_c calculation
            temperature = "global_fields.g3d.θ",         # 3D temperature field (for initial_temperature)
            b = "global_fields.gh.b",                    # Bed elevation (static, but useful for reference)
            history = "global_fields.g3d.strain_history" 
            )

    output_freq = 0.0125/365.25 #0.1
    out_dir = "./output/Sorgenfri_2022_150res_min_thick10_glen_b_damage_true_instant_healing_false_ISMIP7_prep_merge_test_thanasis_dev_MPI"
       
   isdir(out_dir) && rm(out_dir, force = false, recursive = false)
   mkdir(out_dir) #make a clean folder for outputs

   # save git branch latest commint; for version
   run(`git rev-parse HEAD`) |> wait
   commit = read(`git rev-parse HEAD`, String)
   open(joinpath(out_dir, "git_commit.txt"), "w") do io
      write(io, commit)
   end

   # save the script itsefl
   cp(PROGRAM_FILE,
      joinpath(out_dir, basename(PROGRAM_FILE));
      force=true)

    output_params = OutputParams(outputs = outputs,
                    output_freq = output_freq,
                    output_format = "mat",
                    dump_vel = true,
                    zip_format = "nc",
                    output_path = out_dir)

    # assemble the simulation
    simulation = Simulation(model = model, 
                        timestepping_params = timestepping_params, 
                        output_params = output_params)

    run_simulation!(simulation)

end

main()
