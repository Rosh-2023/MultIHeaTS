import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
import numpy as np

def use_latex():
    tex_fonts = {
        # Use LaTeX to write all text
        "text.usetex": True,
        "font.family": "serif",
        # Use 10pt font in plots, to match 10pt font in document
        "axes.labelsize": 13,
        "font.size": 11,
        # Make the legend/label fonts a little smaller
        "legend.fontsize": 11,
        "xtick.labelsize": 11,
        "ytick.labelsize": 11,
    }
    plt.rcParams.update(tex_fonts)


def plot_multi_temp(spaces, temps, n_curves=10):
    """Plot multiple temperature profiles chosen evenly among all times."""
    fig, ax = plt.subplots()
    nt = temps.shape[0]
    for it in range(0, nt, nt // n_curves):
        ax.plot(spaces, temps[it], label=f"{it}")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("Temperature (K)")
    ax.set_xscale("log")
    plt.legend()
    plt.show()

def plot_temp(spaces, temps, it, interf=0):
    """Plot one temperature profile at one time."""
    mean_temp = temps[it].mean()
    fig, ax = plt.subplots()
    ax.axvline(x=interf, alpha=0.2, linestyle="-", color="black", label="Interface")
    ax.plot(spaces, temps[it])
    ax.set_xlabel("Depth (m)")
    ax.set_ylabel("Temperature (K)")
    ax.set_ylim(temps.min(), temps.max())
    ax.set_xlim(0, spaces.max())
    ax.set_xscale("symlog")
    plt.title("Bilayer temperature profile snapshot")
    plt.legend()
    plt.show()


def animate_function(spaces, temps, interf=0, step=1, frames=None, save=False):
    """Plot an animation of the temperature with time"""
    frames = temps.shape[0] // step if frames is None else frames
    fig, ax = plt.subplots()
    (line,) = ax.plot([])
    ax.axvline(x=interf, alpha=0.6, linestyle="--", color="grey", label="Interface")

    def animate(it):
        line.set_data((spaces, temps[it * step]))
        # ax.set_title(f"{it}")
        return line

    ax.set_ylabel("Temperature (K)")
    ax.set_xlabel("Depth (m)")
    ax.set_xlim(spaces.min(), spaces.max())
    ax.set_ylim(temps.min(), temps.max())
    ax.set_xscale("symlog")
    anim = FuncAnimation(fig, animate, frames=frames, interval=50, repeat=False)
    plt.title("Temperature Evolution")
    plt.legend()

    if save:
        progress_callback = lambda i, n: print(f"Saving frame {i} of {n}")
        anim.save("../../figures/temp_evo.mp4", progress_callback=progress_callback)
    return anim


def beautiful_animate_function(
    spaces, temps, interf=0, step=1, frames=None, save=False
):
    """Plot an animation of the temperature with time"""
    frames = temps.shape[0] // step if frames is None else frames
    fig, ax = plt.subplots(figsize=(5, 4.5))
    (line,) = ax.plot([], color="#d08770")

    def animate(it):
        line.set_data((spaces, temps[it * step]))
        # ax.set_title(f"{it}")
        return line

    ax.set_ylabel("Temperature (K)")
    ax.set_xlabel("Depth (m)")
    ax.set_xlim(spaces.min(), spaces.max())
    ax.set_ylim(temps.min(), temps.max())
    ax.set_xscale("symlog")

    color = "#eceff4"
    ax.spines[["right", "top"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(color)
    ax.xaxis.label.set_color(color)
    ax.yaxis.label.set_color(color)
    ax.tick_params(axis="x", colors=color)
    ax.tick_params(axis="y", colors=color)
    # ax.set_facecolor("#2e3440")

    anim = FuncAnimation(fig, animate, frames=frames, interval=1, repeat=False)
    plt.title("Temperature Evolution", color=color)

    if save:
        progress_callback = lambda i, n: print(f"Saving frame {i} of {n}")
        anim.save(
            "../../figures/temp_evo.gif",
            dpi=100,
            savefig_kwargs={"transparent": True, "facecolor": "#333238"},
            progress_callback=progress_callback,
        )
    return anim
def plot_spaces_bi(spaces,I1,I2,p1,p2,d,transition,method):
    I1="{:.2f}".format(I1)
    I2="{:.2f}".format(I2)
    fig, ax = plt.subplots(figsize=(10, 5))
    ax.plot(spaces,'bo',linestyle="solid",markersize=3,label ="Space sampling")

    ax.axhline(y=d, linestyle='--', color='black', label='End of first layer')
    ax.axhline(y=(d+transition), linestyle='--', color='red', label='Start of second layer')
    
    #ax.set_xlim(left=0)
    #ax.set_xscale('symlog', linthresh=100*prof.spaces[1])
    #ax.set_xscale('log')
    fig.suptitle('Depth sampling  in the case of '+ method+ ' for $I_{1}$ = '+str(I1)+', $I_{2}$ = '+str(I2)+' MKS, i.e., $p_{1}$ = '+str(p1)+' $p_{2}$ = '+str(p2))
    ax.set_xlabel('Count')
    ax.set_ylabel("Depth (m)")
    ax.legend()
    plt.show()
    
def plot_properties_mono(spaces,proprty,label1,ylabel,I,p,method):
    fig, ax = plt.subplots(figsize=(10, 5))
    ax.plot(spaces, proprty,  color='red',label =label1)
    #ax.set_xlim(left=0)
    #ax.set_xscale('symlog', linthresh=100*prof.spaces[1])
    #ax.set_xscale('log')
    if isinstance(p, np.ndarray):        
        p=p[0]
    else:
        p=p
    if isinstance(I, np.ndarray):
        I=I[0]
    else:
        I=I  
    I="{:.2f}".format(I)
    fig.suptitle(label1 +' profile with '+ method+ ' method for $I$ = '+str(I)+' MKS, i.e., $p$ = '+str(p))
    ax.set_xlabel('Depth (m)')
    #ax.set_ylabel('K (W.m-1.K-2)')
    ax.set_ylabel(label1+ ylabel)
    ax.legend()
    plt.show()
def plot_properties_bi(spaces,proprty,label1,ylabel,I1,I2,p1,p2,d,transition,method):
    fig, ax = plt.subplots(figsize=(10, 5))
    ax.plot(spaces,proprty, "ro" ,linestyle="solid",label =label1)

    ax.axvline(x=d, linestyle='--', color='black', label='End of first layer')
    ax.axvline(x=(d+transition), linestyle='--', color='red', label='Start of second layer')
    
    #ax.set_xlim(left=0)
    #ax.set_xscale('symlog', linthresh=100*prof.spaces[1])
    #ax.set_xscale('log')
    I1="{:.2f}".format(I1)
    I2="{:.2f}".format(I2)
    fig.suptitle(label1+' profile with '+ method+ ' method for $I_{1}$ = '+str(I1)+', $I_{2}$ = '+str(I2)+' MKS, i.e., $p_{1}$ = '+str(p1)+', $p_{2}$ = '+str(p2))
    ax.set_xlabel('Depth (m)')
    #ax.set_ylabel('K (W.m-1.K-2)')
    ax.set_ylabel(label1+ ylabel)
    ax.legend()
    plt.show()
def plot_properties_multi(spaces,proprty,label1,ylabel,method):
    fig, ax = plt.subplots(figsize=(10, 5))
    ax.plot(spaces,proprty,linestyle="solid",label =label1)

    #ax.axvline(x=100*H, linestyle='--', color='black', label='Scale height')
    
    
    #ax.set_xlim(left=0)
    #ax.set_xscale('symlog', linthresh=100*prof.spaces[1])
    #ax.set_xscale('log')
    fig.suptitle('Multi-layer '+label1+' profile in the case of '+ method +' method')
    ax.set_xlabel('Depth (m)')
    #ax.set_ylabel('K (W.m-1.K-2)')
    ax.set_ylabel(label1+ ylabel)
    ax.legend()
    plt.show()



def Monolayer_temp_plot_at_specfic_time(spaces, temps,DSD,SSD, Lat, Long, I,p,method):
    """Plot  temperature profiles chosen at specific time ."""
    fig, ax = plt.subplots(figsize=(10, 5))
  
    #ax.plot(100*spaces[1:],np.diff(temps[it])/np.diff(spaces), color='red',label ="T(z)")
    ax.plot(spaces,temps, color='red',label ="T(z)")
    #ax.set_xlim(left=0)
    #ax.set_xscale('symlog', linthresh=100*spaces[1])
    ax.set_xlabel('Depth (m)')
    ax.set_ylabel('Temperature (K)')
    
    ax.axvline(x=DSD, linestyle='--', color='black', label='δ_day')
    ax.axvline(x=SSD, linestyle='--', color='green', label='δ_season')
    if isinstance(p, np.ndarray):
        p=p[0]
    else:
        p=p  
    if isinstance(I, np.ndarray):
        I=I[0]
    else:
        I=I 
        
    I="{:.2f}".format(I)
    fig.suptitle(f'Monolayer temp. profile ($I$={I} MKS, $p$={p}) at Lat={Lat}, Long={Long} with {method} method')
    
  
    
    ax.legend()
    plt.show()
    
def dt_dx_plot_at_specfic_time(spaces,temps,DSD,SSD, Lat, Long, I,p,method):
    """Plot  temperature profiles chosen at specific time ."""
    fig, ax = plt.subplots(figsize=(10, 5))
    
    ax.plot(spaces[1:],np.diff(temps)/np.diff(spaces), color='red',label ="T(z)")
    
    #ax.set_xlim(left=0)
    #ax.set_xscale('symlog', linthresh=100*spaces[1])
    ax.set_xlabel('Depth (m)')
    ax.set_ylabel('dT/dx')
    
    ax.axvline(x=DSD, linestyle='--', color='black', label='δ_day')
    ax.axvline(x=SSD, linestyle='--', color='green', label='δ_season')
    if isinstance(p, np.ndarray):
        p=p[0]
    else:
        p=p 
    
    if isinstance(I, np.ndarray):
        I=I[0]
    else:
        I=I 
    I="{:.2f}".format(I)
    fig.suptitle(f'dT/dx profile ($I$={I} MKS, $p$={p}) at Lat={Lat}, Long={Long} with {method} method')
    
  
    
    ax.legend()
    plt.show()

def Bilayer_temp_plot_at_specfic_time(spaces,temps,d,TLDSD,BLDSD,TLSSD,BLSSD, Lat, Long, I1, I2,p1,p2,transition, method):
    """Plot  temperature profiles chosen at specific time ."""
    I1="{:.2f}".format(I1)
    I2="{:.2f}".format(I2)
    fig, ax = plt.subplots(figsize=(10, 5))
    
    ax.plot(spaces, temps,color='red',label ="T(z)")
    ax.set_xlim(left=0)
    ax.set_xscale('symlog', linthresh=spaces[1])
    ax.set_xlabel('Depth (m)')
    ax.set_ylabel('Temperature (K)')
    
    ax.axvline(x=TLDSD, linestyle='--', color='black', label='δ_day_top')
    ax.axvline(x=TLSSD, linestyle='--', color='green', label='δ_season_top')
    ax.axvline(x=BLDSD, linestyle='dotted', color='black', label='δ_day_bot')
    ax.axvline(x=BLSSD, linestyle='dotted', color='green', label='δ_season_bot')
    ax.axvline(x=d, linestyle='--', color='red', label='End of first layer')
    ax.axvline(x=(d+transition), linestyle='-.', color='red', label='Start of second layer')
    
    
    fig.suptitle(f'Bilayer temp. profile ($I_1$={I1}, $I_2$={I2} MKS, i.e. $p_1$={p1}, $p_2$={p2} with d={100*d} cm) at Lat={Lat}, Long={Long} with {method} method')
    
    ax.legend()
    plt.show()

def multilayer_temp_plot_at_specfic_time(spaces,temps, Lat, Long, method):
    """Plot  temperature profiles chosen at specific time ."""
    fig, ax = plt.subplots(figsize=(10, 5))
    
    ax.plot(spaces, temps,color='red',label ="T(z)")
    ax.set_xlim(left=0)
    ax.set_xscale('symlog', linthresh=spaces[1])
    ax.set_xlabel('Depth (m)')
    ax.set_ylabel('Temperature (K)')
    
  
    fig.suptitle(f'Multi-layer temp. profile at Lat={Lat}, Long={Long} with {method} method')
    
    ax.legend()
    plt.show()
