using Plots, Interpolations, Statistics
using GeoModBox.AdvectionEquation.TwoD
using GeoModBox.InitialCondition, GeoModBox.Tracers.TwoD
using Base.Threads
using Printf, TimerOutputs, LaTeXStrings, Measures, Random

function Advection_2D_ResTest()
to      =   TimerOutput()
@printf("Running on %d thread(s)\n", nthreads())

nrnxny      =   6
Scheme      =   ["upwind","slf","semilag","markers"]
ns          =   size(Scheme,1)
@show ns
save_fig    =   -1

# Statistical Parameter ============================================== #
St      = (
    nxny        =   zeros(ns,nrnxny),
    ε2          =   zeros(ns,nrnxny),   # relative L2 error
    Amax        =   zeros(ns,nrnxny),   # peak preservation
    Amin        =   zeros(ns,nrnxny),   # undershoot
    εM          =   zeros(ns,nrnxny),   # conservation error
)
p3 = plot(layout=(2,2),
        dpi = 300, size=(1200,900))
panel   =   ["a)","b)","c)","d)"]
# -------------------------------------------------------------------- #
# Define Initial Condition =========================================== #
# Temperature --- 
#   1) circle, 2) gaussian, 3) block
# Velocity --- 
#   1) RigidBody, 2) ShearCell
Ini         =   (T=:circle,V=:RigidBody,) 
# -------------------------------------------------------------------- #
# Model Constants ==================================================== #
M   =   (
    xmin    =   0.0,
    xmax    =   1.0,
    ymin    =   0.0,
    ymax    =   1.0,
)
BC  =   ()  # dummy
# -------------------------------------------------------------------- #
# Plot constants ===================================================== #
Pl  =   (
    inc         =   5,
    sc          =   1.0e9,
    Minc        =   1, 
    Msz         =   0.2,
)
# -------------------------------------------------------------------- #
@timeit to "AdvectionScLoop" begin
for m = 1:ns # Loop over advection schemes
    # Define Numerical Scheme ======================================== #
    FD          =   (Method     = (Adv=Scheme[m],),)    
    @printf("Advection Scheme: %s\n ",string(FD.Method.Adv))
    # ---------------------------------------------------------------- #
    @timeit to "ResolutionLoop" begin
    for l = 1:nrnxny # Loop over differnet resolutions
        # Numerical Constants ======================================== #
        NC  =   (
            x       =   l*20,       # Number of horizontal centroids
            y       =   l*20,       # Number of vertical centroids
        )
        display(string("nx = ",NC.x,", ny = ",NC.y))
        NV =   (
            x       =   NC.x + 1,   # Number of horizontal vertices
            y       =   NC.y + 1,   # Number of vertical vertices
        )
        Δ   =   (
            x   =   (abs(M.xmin)+M.xmax)/NC.x,
            y   =   (abs(M.ymin)+M.ymax)/NC.y,
        )
        # ------------------------------------------------------------ #
        # Grid ======================================================= #
        x   =   (
            c       =   LinRange(M.xmin + Δ.x/2.0, M.xmax - Δ.x/2.0, NC.x),
            ce      =   LinRange(M.xmin - Δ.x/2.0, M.xmax + Δ.x/2.0, NC.x+2),
            v       =   LinRange(M.xmin, M.xmax , NV.x)    
        )
        y       = (
            c       =   LinRange(M.ymin + Δ.y/2.0, M.ymax - Δ.y/2.0, NC.y),
            ce      =   LinRange(M.ymin - Δ.y/2.0, M.ymax + Δ.y/2.0, NC.y+2),
            v       =   LinRange(M.ymin, M.ymax, NV.y),    
        )
        x1      =   ( 
            c2d     =   x.c .+ 0*y.c',
            v2d     =   x.v .+ 0*y.v', 
            vx2d    =   x.v .+ 0*y.ce',
            vy2d    =   x.ce .+ 0*y.v',
        )
        x   =   merge(x,x1)
        y1      =   (
            c2d     =   0*x.c .+ y.c',
            v2d     =   0*x.v .+ y.v',
            vx2d    =   0*x.v .+ y.ce',
            vy2d    =   0*x.ce .+ y.v',
        )
        y   =   merge(y,y1)
        # ------------------------------------------------------------ #
        # Animationsettings ========================================== #
        path        =   string("./examples/AdvectionEquation/Results/")
        anim        =   Plots.Animation(path, String[] )
        filename    =   string("2D_advection_",Ini.T,"_",Ini.V,
                                "_",FD.Method.Adv,"_",NC.x,"_",NC.y,
                                "_nth_",nthreads())
        # ------------------------------------------------------------ #
        # Array Initialization ======================================= #
        D       =   (
            T       =   zeros(Float64,(NC.x,NC.y)),
            T_ex    =   zeros(Float64,(NC.x+2,NC.y+2)),
            T_exo   =   zeros(Float64,(NC.x+2,NC.y+2)),
            Told_ex =   zeros(Float64,(NC.x+2,NC.y+2)),
            vx      =   zeros(Float64,(NV.x,NV.y+1)),
            vy      =   zeros(Float64,(NV.x+1,NV.y)),    
            vxc     =   zeros(Float64,(NC.x,NC.y)),
            vyc     =   zeros(Float64,(NC.x,NC.y)),
            vc      =   zeros(Float64,(NC.x,NC.y)),
            wt      =   zeros(Float64,(NC.x,NC.y)),
            wte     =   zeros(Float64,(NC.x+2,NC.y+2)),
            wtv     =   zeros(Float64,(NV...)),
            Tmax    =   [0.0],
            Tmin    =   [0.0],
        )
        # Initial Condition ========================================== #
        @timeit to "IniCondition" begin
        # Temperature ---
        IniTemperature!(Ini.T,M,NC,D,x,y)
        if FD.Method.Adv == "slf"
            D.T_exo    .=  D.T_ex
        end
        D.Tmax[1]   =   maximum(D.T_ex)
        D.Tmin[1]   =   minimum(D.T_ex)
        T0          =   copy(D.T_ex[2:end-1,2:end-1])
        Tb          =   minimum(T0);   ΔTa = maximum(T0) - Tb
        Iano0       =   sum(T0 .- Tb) * Δ.x * Δ.y
        # Anomaly centre and equivalent radius from the initial field ---
        wA          =   T0 .- Tb
        xa          =   sum(x.c2d .* wA) / sum(wA)
        ya          =   sum(y.c2d .* wA) / sum(wA)
        ra          =   sqrt(count(wA .> 0.5*ΔTa) * Δ.x * Δ.y / π)
        rdiag       =   2.0 * ra                       # radius of diagnostic region
        mask        =   @. (x.c2d - xa)^2 + (y.c2d - ya)^2 <= rdiag^2
        # D.Tmean[1]  =   (D.Tmax[1]+D.Tmin[1])/2
        # Velocity ---
        IniVelocity!(Ini.V,D,BC,NV,Δ,M,x,y)            # [ m/s ]
        # Get the velocity on the centroids ---
        @threads for i = 1:NC.x
            for j = 1:NC.y
                D.vxc[i,j]  = (D.vx[i,j+1] + D.vx[i+1,j+1])/2
                D.vyc[i,j]  = (D.vy[i+1,j] + D.vy[i+1,j+1])/2
            end
        end
        @. D.vc        = sqrt(D.vxc^2 + D.vyc^2)
        end
        # ------------------------------------------------------------ #
        # Time ======================================================= #
        T   =   ( 
            tmax    =   [0.0],  
            Δfac    =   1.0,    # Courant time factor, i.e. dtfac*dt_courant
            Δ       =   [0.0],
        )
        ω           =   1.0 / ((M.ymax - M.ymin) * 100.0*60.0*60.0*24.0*365.25)  # [1/s]
        T.tmax[1]   =   2π / ω
        T.Δ[1]      =   T.Δfac * minimum((Δ.x,Δ.y)) / 
                        (sqrt(maximum(abs.(D.vx))^2 + maximum(abs.(D.vy))^2))   # CFL
        nt          =   ceil(Int, T.tmax[1] / T.Δ[1])
        T.Δ[1]      =   T.tmax[1] / nt            # nt*Δt = one period
        # ------------------------------------------------------------ #
        # Tracer Advection =========================================== #
        if FD.Method.Adv == "markers"
            @timeit to "TracerIni" begin
            # Tracer Initialization ---
            nmx,nmy     =   5,5
            noise       =   1
            nmark       =   nmx*nmy*NC.x*NC.y
            Aparam      =   :thermal
            MPC         =   (
                c       =   zeros(Float64,(NC.x,NC.y)),
                v       =   zeros(Float64,(NV.x,NV.y)),
                th      =   zeros(Float64,(nthreads(),NC.x,NC.y)),
                thv     =   zeros(Float64,(nthreads(),NV.x,NV.y)),
            )
            MAVG        = (
                PC_th   =   [similar(D.wte) for _ = 1:nthreads()],  # per thread
                PV_th   =   [similar(D.wtv) for _ = 1:nthreads()],   # per thread
                wte_th  =   [similar(D.wte) for _ = 1:nthreads()],  # per thread
                wtv_th  =   [similar(D.wtv) for _ = 1:nthreads()],  # per thread
            )
            Random.seed!(42)
            Ma      =   IniTracer2D(Aparam,nmx,nmy,Δ,M,NC,noise,0,0)
            # RK4 weights ---
            rkw     =   1.0/6.0*[1.0 2.0 2.0 1.0]   # for averaging
            rkv     =   1.0/2.0*[1.0 1.0 2.0 2.0]   # for time stepping
            # Interpolate on centroids ---
            @threads for k = 1:nmark
                Ma.T[k] =   FromCtoM(D.T_ex, k, Ma, x, y, Δ, NC)
            end
            ΔT_grid     =   zeros(Float64,(NC.x+2,NC.y+2))
            # Count marker per cell ---
            CountMPC(Ma,nmark,MPC,M,x,y,Δ,NC,NV)
            end
        end
        # ------------------------------------------------------------ #
        # Visualize initial condition -------------------------------- #
        if FD.Method.Adv == "markers"
            p = heatmap(x.c,y.c,(D.T./D.Tmax)',color=:thermal, 
                    aspect_ratio=:equal,xlims=(M.xmin, M.xmax), 
                    ylims=(M.ymin, M.ymax),clims=(0.5, 1.0),
                    colorbar=true, size = (1200,600), dpi = 300,
                                        title= latexstring("\\mathrm{", string(FD.Method.Adv), "}"),
                    layout=(1,2),subplot=1)
            quiver!(p,x.c2d[1:Pl.inc:end,1:Pl.inc:end],
                    y.c2d[1:Pl.inc:end,1:Pl.inc:end],
                    quiver=(D.vxc[1:Pl.inc:end,1:Pl.inc:end].*Pl.sc,
                            D.vyc[1:Pl.inc:end,1:Pl.inc:end].*Pl.sc),        
                    color="white",
                    layout=(1,2),subplot=1)
            heatmap!(p,x.c,y.c,MPC.c',color=:inferno, 
                    aspect_ratio=:equal,
                    xlims=(M.xmin, M.xmax), 
                    ylims=(M.ymin, M.ymax),
                    colorbar=true,clims=(0.0, 18.0),
                    layout=(1,2),subplot=2)
        else
            p = heatmap(x.c , y.c, (D.T./D.Tmax)', 
                    color=:thermal, colorbar=true, aspect_ratio=:equal, 
                    xlabel= L"x", ylabel= L"z", 
                    title= latexstring("\\mathrm{", string(FD.Method.Adv), "}"),
                    xlims=(M.xmin, M.xmax), 
                    ylims=(M.ymin, M.ymax), 
                    clims=(0.5, 1.0),
                    size = (900,900), dpi = 300,
                    guidefontsize = 20, tickfontsize = 20,
                    right_margin = 10mm,
                    titlefontsize = 20,
                    )
            quiver!(p,x.c2d[1:Pl.inc:end,1:Pl.inc:end],y.c2d[1:Pl.inc:end,1:Pl.inc:end],
                    quiver=(D.vxc[1:Pl.inc:end,1:Pl.inc:end].*Pl.sc,
                            D.vyc[1:Pl.inc:end,1:Pl.inc:end].*Pl.sc),        
                    color="white")
        end
        if save_fig == 1
            Plots.frame(anim)
        elseif save_fig == 0
            display(p)
        end
        # ------------------------------------------------------------ #
        # Time Loop ================================================== #
        for i = 1:nt
            if FD.Method.Adv == "upwind"
                upwindc2D!(D.T,D.T_ex,D.vxc,D.vyc,NC,T.Δ[1],Δ.x,Δ.y)
            elseif FD.Method.Adv == "slf"
                slfc2D!(D.T,D.T_ex,D.T_exo,D.vxc,D.vyc,NC,T.Δ[1],Δ.x,Δ.y)
            elseif FD.Method.Adv == "semilag"
                semilagc2D!(D.T,D.T_ex,D.vxc,D.vyc,D.vxc,D.vyc,x,y,T.Δ[1])
            elseif FD.Method.Adv == "markers"
                @. ΔT_grid     =   D.T_ex - D.Told_ex
                @threads for k = 1:nmark
                    local ΔTm       =   FromCtoM(ΔT_grid, k, Ma, x, y, Δ, NC)
                    Ma.T[k]     += ΔTm
                end
                # Advect markers ---
                AdvectTracer2D(Ma,nmark,D,x,y,T.Δ[1],Δ,NC,rkw,rkv)
                CountMPC(Ma,nmark,MPC,M,x,y,Δ,NC,NV)
                # Interpolate temperature from markers to grid ---
                Markers2Cells(Ma,nmark,MAVG.PC_th,D.T_ex,MAVG.wte_th,D.wte,x,y,Δ,Aparam,0)           
                D.T     .=  D.T_ex[2:end-1,2:end-1]
            end
            # Plot Solution ---
            if save_fig >= 0 && (mod(i,10) == 0 || i == nt)
                if FD.Method.Adv == "markers"
                    p = heatmap(x.c,y.c,(D.T./D.Tmax)',color=:thermal, 
                            aspect_ratio=:equal,xlims=(M.xmin, M.xmax), 
                            ylims=(M.ymin, M.ymax),clims=(0.5, 1.0),
                            colorbar=true, size = (1200,600), dpi = 300,
                                                title= latexstring("\\mathrm{", string(FD.Method.Adv), "}"),
                            layout=(1,2),subplot=1)
                    quiver!(p,x.c2d[1:Pl.inc:end,1:Pl.inc:end],
                            y.c2d[1:Pl.inc:end,1:Pl.inc:end],
                            quiver=(D.vxc[1:Pl.inc:end,1:Pl.inc:end].*Pl.sc,
                                    D.vyc[1:Pl.inc:end,1:Pl.inc:end].*Pl.sc),        
                            color="white",
                            layout=(1,2),subplot=1)
                    heatmap!(p,x.c,y.c,MPC.c',color=:inferno, 
                            aspect_ratio=:equal,
                            xlims=(M.xmin, M.xmax), 
                            ylims=(M.ymin, M.ymax),
                            colorbar=true,clims=(0.0, 18.0),
                            layout=(1,2),subplot=2)
                else
                    p = heatmap(x.c , y.c, (D.T./D.Tmax)', 
                            color=:thermal, colorbar=true, aspect_ratio=:equal, 
                            xlabel= L"x", ylabel= L"z", 
                            title= latexstring("\\mathrm{", string(FD.Method.Adv), "}"),
                            xlims=(M.xmin, M.xmax), 
                            ylims=(M.ymin, M.ymax), 
                            clims=(0.5, 1.0),
                            size = (900,900), dpi = 300,
                            guidefontsize = 20, tickfontsize = 20,
                            right_margin = 10mm,
                            titlefontsize = 20,
                            )
                    quiver!(p,x.c2d[1:Pl.inc:end,1:Pl.inc:end],y.c2d[1:Pl.inc:end,1:Pl.inc:end],
                            quiver=(D.vxc[1:Pl.inc:end,1:Pl.inc:end].*Pl.sc,
                                    D.vyc[1:Pl.inc:end,1:Pl.inc:end].*Pl.sc),        
                            color="white")
                end
                if save_fig == 1
                    Plots.frame(anim)
                elseif save_fig == 0
                    display(p)                        
                end
            end
            if FD.Method.Adv == "markers"
                # Update old temperature field ---
                @. D.Told_ex    =   D.T_ex
            end
        end # End Time loop    
        # Save Animation ============================================= #
        if save_fig == 1
            # Write the frames to a GIF file
            Plots.gif(anim, string( path, filename, ".gif" ), fps = 15)
            foreach(rm, filter(startswith(string(path,"00")), readdir(path,join=true)))
        elseif save_fig == 0
            display(plot(p))
        end
        # Statistical Values for Each Scheme and Resolution ---
        Tf              =   D.T
        St.nxny[m,l]    =   1/NC.x/NC.y
        St.ε2[m,l]      =   sqrt(sum((Tf .- T0).^2)) / sqrt(sum((T0 .- Tb).^2))
        St.Amax[m,l]    =   (maximum(Tf[mask]) - Tb) / ΔTa
        St.Amin[m,l]    =   (minimum(Tf[mask]) - Tb) / ΔTa
        St.εM[m,l]      =   (sum(Tf .- Tb) * Δ.x * Δ.y - Iano0) / Iano0
        @printf("%-8s nx = %4d  ε2 = %.3e  Amax = %.4f  Amin = %.4f  εM = %.3e\n",
                Scheme[m], NC.x, St.ε2[m,l], St.Amax[m,l], St.Amin[m,l], St.εM[m,l])
        # ------------------------------------------------------------ #
        # Generate final summarizing plot ------------------------------ #
        if l == 5
            if FD.Method.Adv == "upwind"
                xlab = ""
                xf      =   _ -> ""
                ylab = L"z"
                yf      = :auto
            elseif FD.Method.Adv == "slf"
                xlab    = ""
                xf      =   _ -> ""
                ylab    = ""
                yf      =  _ -> ""
            elseif FD.Method.Adv == "semilag"
                xlab    = L"x"
                xf      = :auto
                ylab    = L"z"
                yf      = :auto
            elseif FD.Method.Adv == "markers"
                xlab    = L"x"
                xf      = :auto
                ylab    = ""
                yf      =  _ -> ""
            end
            heatmap!(p3,x.c , y.c, (D.T./D.Tmax)', 
                    color=:thermal, colorbar=true, aspect_ratio=:equal, 
                    xlabel= xlab, ylabel= ylab, 
                    title= latexstring("\\mathrm{",panel[m],"\\quad ",
                             string(FD.Method.Adv), "}"),
                    xformatter = xf, 
                    yformatter = yf,
                    xlims=(M.xmin, M.xmax), 
                    ylims=(M.ymin, M.ymax), 
                    clims=(0.5, 1.0),
                    guidefontsize = 20, tickfontsize = 12,
                    titlefontsize = 20,
                    subplot=m,
                    )
            quiver!(p3,x.c2d[1:Pl.inc:end,1:Pl.inc:end],y.c2d[1:Pl.inc:end,1:Pl.inc:end],
                    quiver=(D.vxc[1:Pl.inc:end,1:Pl.inc:end].*Pl.sc,
                            D.vyc[1:Pl.inc:end,1:Pl.inc:end].*Pl.sc),        
                    color="white",subplot=m)
        end
    end # End resolution loop

    end
end # End method loop

end
if save_fig == 1 || save_fig == -1
    savefig(p3,string("./examples/AdvectionEquation/",
                        "Results/2D_advection_",Ini.T,"_",
                        Ini.V,"_SummaryFigure.png"))
elseif save_fig == 0
    display(p3)
end
q   =   plot(layout=(2,2), size=(1200,900), dpi=300,
             left_margin=5mm, bottom_margin=5mm)
xl   =   (0.8*minimum(St.nxny), 1.25*maximum(St.nxny))   # before the loop
ytop =  3.0                                              # upper limit panel a
for m = 1:ns
    st  =   St.ε2[m,:] .< 10.0              # stable runs
    us  =   .!st                            # unstable runs (slf at 120×120)
    c   =   palette(:default)[m]
    # a) relative L2 error — unstable runs shown as crosses
    plot!(q, St.nxny[m,st], St.ε2[m,st], marker=:circle, color=c,
          label=Scheme[m], legend=:bottomright,xlims=xl,ylims=(0.1, ytop),
          xaxis=:log, yaxis=:log, xlabel=L"1/(nx \cdot ny)",
          ylabel=L"\varepsilon_2", title="a) relative L2 error", subplot=1)
    if any(us)
        scatter!(q, St.nxny[m,us], fill(0.85*ytop, count(us)), marker=:xcross,
                markersize=7, markerstrokewidth=2, color=c, label="", subplot=1)
        annotate!(q, St.nxny[m,us][1]*1.15, 0.85*ytop,
                text("unstable (ε₂ ≈ $(round(Int, St.ε2[m,us][1])))", 8, :left, c),
                subplot=1)
    end
    # b) peak preservation
    plot!(q, St.nxny[m,st], St.Amax[m,st], marker=:circle, color=c, label="",
          xaxis=:log, ylims=(0.0, 1.6), xlabel=L"1/(nx \cdot ny)",xlims=xl,
          ylabel=L"A_{\max}", title="b) peak preservation", subplot=2)
    # c) undershoot
    plot!(q, St.nxny[m,st], St.Amin[m,st], marker=:circle, color=c, label="",
          xaxis=:log, ylims=(-0.5, 0.2), xlabel=L"1/(nx \cdot ny)",xlims=xl,
          ylabel=L"A_{\min}", title="c) undershoot", subplot=3)
    # d) conservation error
    plot!(q, St.nxny[m,st], abs.(St.εM[m,st]) .+ eps(), marker=:circle,
          color=c, label="",xlims=xl,
          xaxis=:log, yaxis=:log, xlabel=L"1/(nx \cdot ny)",
          ylabel=L"|\varepsilon_M|", title="d) conservation error", subplot=4)
end
hline!(q, [1.0], ls=:dash, color=:black, label="", xlims=xl, subplot=2)
hline!(q, [0.0], ls=:dash, color=:black, label="", xlims=xl, subplot=3)
# --------------------------------------------------------------------- #
# Save Final Figure =================================================== #
if save_fig == 1 || save_fig == -1
    savefig(q,string("./examples/AdvectionEquation/",
                        "Results/2D_advection_",Ini.T,"_",
                        Ini.V,"_ResTest.png"))
elseif save_fig == 0
    display(q)
end
# --------------------------------------------------------------------- #
display(to)
end # Function end

Advection_2D_ResTest()