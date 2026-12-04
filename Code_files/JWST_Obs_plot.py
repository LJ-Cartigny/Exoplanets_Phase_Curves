#!/usr/bin/env python3
# -*- coding: utf-8 -*-

# Louis-Julien Cartigny
# April 2025
# Placement of the JWST observations on the phase curves

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.ticker import MultipleLocator
# from adjustText import adjust_text
# from matplotlib import container
import matplotlib as mpl
from astropy.time import Time
from pathlib import Path
# racine du projet (Exoplanets_Phase_Curves/)
Code_files_DIR = Path(__file__).resolve().parents[1] / "Code_files"

from Code_files.Phase_curve_TTV import phase_curve_simulation
from Code_files.JWST_Obs_simu import phase_curve_visit
from Code_files.Flux_wavelength import integrate_flux_model_mJy

# Set the style for the plots

mpl.rcParams.update({
    'font.size': 20,
    'axes.labelsize': 20,
    'axes.titlesize': 20,
    'xtick.labelsize': 18,
    'ytick.labelsize': 18,
    'legend.fontsize': 18,
    'figure.figsize': (26,16),
    # 'figure.figsize': (16,10), # For article
    'lines.linewidth': 2,
    # 'grid.alpha': 0.5,
    # 'grid.linestyle': '--',
})

# Parameters

nb_points = 100000

Keplerian = True

planets = 'defgh'

redistribution = 0 # 0 for bare rocks, 1 for thick atmospheres (0 by default if comparison is True)

filter = 'F1500W'

unit = 'ppm' # 'ppm' or 'mJy' ('mJy' by default if plot_obs_points is True or model is 'phoenix')

model = 'sphinx' # 'phoenix' or 'sphinx'

save_plots = False # Write True if you want to save the plots

show_plots = True # Write True if you want to show the plots

do_simulation = False # Write True if the simulation hasn't been done yet

plot_individual_planets = False # Write True if you want to plot the individual planets as bare rocks to see their phases

comparison = True # Write True if you want to compare the bare rock and thick atmosphere cases

plot_obs_curves = False # Write True if you want to plot the curve to show the observations times

plot_obs_points = True # Write True if you want to plot the observations points (in mJy) on the phase curves

remove_inner_planet_flux = True # Write True if you want to remove the flux of the inner planets from the observed fluxes

points_offset = True # Write True if you want to add an offset to the observation points to place them closer to the phase curves (useful if the observations are too far from the phase curves)


# def plot_jwst_phase_curves(planets,
#                            filter,
#                            model,
#                            nb_points=10000,
#                            Keplerian=True,
#                            redistribution=0,
#                            unit='mJy',
#                            save_plots=False,
#                            do_simulation=False,
#                            plot_individual_planets=True,
#                            comparison=True,
#                            plot_obs_points=True,
#                            points_offset=False):
#     pass


# Simulations

program_ID, visit, t_start, t_end, filter_obs, flux_obs, err_obs, planet_obs = np.loadtxt(Code_files_DIR / "JWST_Obs_times.csv", delimiter=',', skiprows=2, unpack=True,dtype=str, usecols=(0,1,2,3,4,7,8,9))

flux_obs = flux_obs.astype(float)
err_obs = err_obs.astype(float)

t_start = Time(t_start, format='isot', scale='tdb')
t_end = Time(t_end, format='isot', scale='tdb')

t_start.format = 'jd'
t_end.format = 'jd'

t_start = t_start.jd
t_end = t_end.jd

t_start -= 2450000
t_end -= 2450000

nb_days = np.max(t_end) - np.min(t_start) + 3
t0 = np.min(t_start)-1.5

print("t0 = ", t0)
print("t_end = ", t0+nb_days)
print("nb_days = ", nb_days)

if comparison:
    redistribution = 0

if plot_obs_points or model=='phoenix':
    unit = 'mJy' # If we plot the observed fluxes or use the PHOENIX model, we use mJy as unit
    flux_star_mJy = integrate_flux_model_mJy(filter,model=model) # Compute the flux of the star in mJy
    print(f"Flux of the star in {filter} filter using the {model.upper()} model: {flux_star_mJy:.3e} mJy")
    planets_simu = "bcdefgh"
else:
    planets_simu = planets

if do_simulation:
    phase_curve_visit(planets_simu,redistribution,filter,model,unit,Keplerian=Keplerian)
    print("Simulating the phase curves between t0 and t_end...")
    phase_curve_simulation(t0, nb_days, nb_points=nb_points, planets=planets_simu, redistribution=redistribution, filter=filter, model=model, unit=unit, Keplerian=Keplerian, plot=False,save_plot=True,save_txt=True)
    
    if comparison:
        phase_curve_simulation(t0, nb_days, nb_points=nb_points, planets=planets_simu, redistribution=1, filter=filter, model=model, unit=unit, Keplerian=Keplerian, plot=False,save_plot=True,save_txt=True)

if plot_obs_points:
    errorbar_data = []


# Overall plot

fig_overall = plt.figure()

if plot_individual_planets:
    for p in planets:
        if filter == None:
            t_simu, phase_simu = np.loadtxt(Code_files_DIR / "Phase_curve_TTV_output" / f"phase_curve_{p}_bolometric_{t0}.txt", delimiter=",", skiprows=1, unpack=True)
        else:
            if redistribution == 0:
                t_simu, phase_simu = np.loadtxt(Code_files_DIR / "Phase_curve_TTV_output" / f"phase_curve_{p}_{filter}_{model}_{unit}_{t0}.txt", delimiter=",", skiprows=1, unpack=True)
            else:
                t_simu, phase_simu = np.loadtxt(Code_files_DIR / "Phase_curve_TTV_output" / f"phase_curve_{p}_atm_{filter}_{model}_{unit}_{t0}.txt", delimiter=",", skiprows=1, unpack=True)
        plt.plot(t_simu, phase_simu, '--', label=p+" (bare rock)", linewidth=0.5)

if filter == None:
    t_total_simu, phase_curve_total_simu = np.loadtxt(Code_files_DIR / "Phase_curve_TTV_output" / f"phase_curve_total_{planets}_bolometric_{t0}.txt", delimiter=",",skiprows=1, unpack=True)
else:
    if redistribution == 0:
        t_total_simu, phase_curve_total_simu = np.loadtxt(Code_files_DIR / "Phase_curve_TTV_output" / f"phase_curve_total_{planets}_{filter}_{model}_{unit}_{t0}.txt", delimiter=",",skiprows=1, unpack=True)
        print(f"Phase curve amplitude: {np.max(phase_curve_total_simu)-np.min(phase_curve_total_simu):.3e} {unit}")
    else:
        t_total_simu, phase_curve_total_simu = np.loadtxt(Code_files_DIR / "Phase_curve_TTV_output" / f"phase_curve_total_{planets}_atm_{filter}_{model}_{unit}_{t0}.txt", delimiter=",",skiprows=1, unpack=True)

if comparison:
    t_total_simu_atm, phase_curve_total_simu_atm = np.loadtxt(Code_files_DIR / "Phase_curve_TTV_output" / f"phase_curve_total_{planets}_atm_{filter}_{model}_{unit}_{t0}.txt", delimiter=",",skiprows=1, unpack=True)
    plt.plot(t_total_simu_atm, phase_curve_total_simu_atm, '--', color='grey', label="Total (atmospheres)")

colors = ['blue', 'orange', 'green', 'red', 'purple', 'brown', 'pink']
j = -1

if comparison:
    label_total = "Total (bare rocks)"
else:
    label_total = "Total flux"

line, = plt.plot(t_total_simu, phase_curve_total_simu, '-', color='black', label=label_total)


# Plot the visits

visit_labels = []

for i in range(len(t_start)):
    t0 = t_start[i]
    flux_visit = flux_obs[i]
    offset = 0

    # To use simulation of the phase curves during the visits
    # if filter == None:
    #     t_visit, phase_curve_total_visit = np.loadtxt(Code_files_DIR / "Phase_curve_TTV_output" / f"phase_curve_total_{planets}_bolometric_{t0}.txt", delimiter=',',skiprows=1, unpack=True)
    # else:
    #     if redistribution == 0:
    #         t_visit, phase_curve_total_visit = np.loadtxt(Code_files_DIR / "Phase_curve_TTV_output" / f"phase_curve_total_{planets}_{filter}_{model}_{unit}_{t0}.txt", delimiter=',',skiprows=1, unpack=True)
    #     else:
    #         t_visit, phase_curve_total_visit = np.loadtxt(Code_files_DIR / "Phase_curve_TTV_output" / f"phase_curve_total_{planets}_atm_{filter}_{model}_{unit}_{t0}.txt", delimiter=',',skiprows=1, unpack=True)


    # To use a mask to color the overall phase curve during the visits
    mask = (t_total_simu >= t_start[i]) & (t_total_simu <= t_end[i])
    t_visit = t_total_simu[mask]
    phase_curve_total_visit = phase_curve_total_simu[mask]

    if i == 0 or program_ID[i] != program_ID[i-1]:
        j+=1
        if plot_obs_curves:
            plt.plot(t_visit, phase_curve_total_visit, color = colors[j], label=program_ID[i], linewidth=3)
        
        if plot_obs_points and filter_obs[i]==filter and (not (np.isnan(flux_visit))):

            # Removing flux from inner planets

            if remove_inner_planet_flux:
                if planet_obs[i] == 'b':
                    p = 'c'
                    t_inner, flux_inner = np.loadtxt(Code_files_DIR / "Phase_curve_TTV_output" / f"phase_curve_{p}_{filter}_{model}_{unit}_{t0}.txt", delimiter=",", skiprows=1, unpack=True)
                    flux_inner -= flux_star_mJy
                    print(f"\nMean flux of planet {p} during {program_ID[i]} visit {visit[i]}: {np.mean(flux_inner):.3e} {unit}")
                elif planet_obs[i] == 'c':
                    p = 'b'
                    t_inner, flux_inner = np.loadtxt(Code_files_DIR / "Phase_curve_TTV_output" / f"phase_curve_{p}_{filter}_{model}_{unit}_{t0}.txt", delimiter=",", skiprows=1, unpack=True)
                    flux_inner -= flux_star_mJy
                    print(f"\nMean flux of planet {p} during {program_ID[i]} visit {visit[i]}: {np.mean(flux_inner):.3e} {unit}")
                else:
                    flux_inner = 0
                    print(f"\nNo inner planet flux to remove during {program_ID[i]} visit {visit[i]}")
        
                flux_visit -= np.mean(flux_inner)

            # Adding offset to the observed points to place them closer to the phase curves (useful if the observations are too far from the phase curves)

            if points_offset and program_ID[i] == 'GTO_1279':
                if model == "phoenix":
                    offset = -0.16
                else:
                    offset = 0.041
            elif points_offset and program_ID[i] == 'GO_5191':
                if model == "phoenix":
                    offset = -0.19
                else:
                    offset = 0.01
            elif points_offset and (program_ID[i] == 'GTO_1177' or program_ID[i] == 'GO_2304'):
                if model == "phoenix":
                    offset = -0.215 
                else:
                    offset = -0.13
            elif points_offset and program_ID[i] == 'GO_3077':
                if model == "phoenix":
                    offset = -0.15 
                else:
                    offset = -0.06
            else:
                offset = 0
            plt.errorbar(np.mean(t_visit), flux_visit+offset, yerr=err_obs[i], fmt='h', color=colors[j], markersize=10, elinewidth=4, capsize=10, label=program_ID[i]+" (observed)", zorder=10)
            errorbar_data.append((np.mean(t_visit), flux_visit+offset, err_obs[i], dict(fmt='h',color=colors[j], markersize=10, elinewidth=4, capsize=10, label=program_ID[i]+" (observed)", zorder=10)))
    else:
        if plot_obs_curves:
            plt.plot(t_visit, phase_curve_total_visit, color = colors[j], linewidth=3)

        if plot_obs_points and filter_obs[i]==filter and (not (np.isnan(flux_visit))):

            # Removing flux from inner planets

            if remove_inner_planet_flux:       
                if planet_obs[i] == 'b':
                    p = 'c'
                    t_inner, flux_inner = np.loadtxt(Code_files_DIR / "Phase_curve_TTV_output" / f"phase_curve_{p}_{filter}_{model}_{unit}_{t0}.txt", delimiter=",", skiprows=1, unpack=True)
                    flux_inner -= flux_star_mJy
                    print(f"Mean flux of planet {p} during {program_ID[i]} visit {visit[i]}: {np.mean(flux_inner):.3e} {unit}")
                elif planet_obs[i] == 'c':
                    p = 'b'
                    t_inner, flux_inner = np.loadtxt(Code_files_DIR / "Phase_curve_TTV_output" / f"phase_curve_{p}_{filter}_{model}_{unit}_{t0}.txt", delimiter=",", skiprows=1, unpack=True)
                    flux_inner -= flux_star_mJy
                    print(f"Mean flux of planet {p} during {program_ID[i]} visit {visit[i]}: {np.mean(flux_inner):.3e} {unit}")
                else:
                    flux_inner = 0
                    print(f"No inner planet flux to remove during {program_ID[i]} visit {visit[i]}")
        
                flux_visit -= np.mean(flux_inner)

            # Adding offset to the observed points to place them closer to the phase curves (useful if the observations are too far from the phase curves)

            if points_offset and program_ID[i] == 'GTO_1279':
                if model == "phoenix":
                    offset = -0.16
                else:
                    offset = 0.04
            elif points_offset and program_ID[i] == 'GO_5191':
                if model == "phoenix":
                    offset = -0.19
                else:
                    offset = 0.01
            elif points_offset and (program_ID[i] == 'GTO_1177' or program_ID[i] == 'GO_2304'):
                if model == "phoenix":
                    offset = -0.215
                else:
                    offset = -0.13
            elif points_offset and program_ID[i] == 'GO_3077':
                if model == "phoenix":
                    offset = -0.15
                else:
                    offset = -0.06
            else:
                offset = 0
            plt.errorbar(np.mean(t_visit), flux_visit+offset, yerr=err_obs[i], fmt='h', color=colors[j], markersize=10, elinewidth=4, capsize=10, zorder=10)
            # errorbar_data.append((np.mean(t_visit), flux_obs[i]+offset, err_obs[i], dict(fmt='h',color=colors[j], markersize=5, elinewidth=2, capsize=5, zorder=10)))
            errorbar_data.append((np.mean(t_visit), flux_visit+offset, err_obs[i], dict(fmt='h',color=colors[j], markersize=10, elinewidth=4, capsize=10, label=program_ID[i]+" (observed)", zorder=10)))
    
    # Add visit label
    if plot_obs_points:
        x_text = np.mean(t_visit)
        y_text = flux_visit+1.5*err_obs[i] + offset
        fontsize = 30
        # plt.text(x_text, y_text, "Visit "+visit[i], fontsize=30, ha='center', va='bottom', color = colors[j], bbox=dict(facecolor='white', alpha=0.6, edgecolor='white', boxstyle='square,pad=0.3'), zorder=10)
        
    else:
        x_text = np.mean(t_visit)
        y_text = np.max(phase_curve_total_visit) + 25
        if program_ID[i] == 'GTO_1177' and visit[i] == '3':
            y_text += 10
        fontsize = 25
        # plt.text(x_text, y_text + 0.5 * np.ptp(phase_curve_total_visit), "Visit "+visit[i], fontsize=25, ha='center', va='bottom', color = colors[j], bbox=dict(facecolor='white', alpha=0.6, edgecolor='white', boxstyle='square,pad=0.3'), zorder=10)
    
    visit_labels.append(plt.text(
        x_text,
        # y_text + 0.5 * np.ptp(phase_curve_total_visit),
        y_text,
        "Visit "+visit[i],
        fontsize=fontsize,
        ha='center',
        va='bottom',
        color=colors[j],
        bbox=dict(facecolor='white', alpha=0.6, edgecolor='white', boxstyle='square,pad=0.3'),
        zorder=10
    ))
    # plt.text(x_text, 1.05*y_text, "Visit "+visit[i], fontsize=12, ha='center', va='bottom', color = colors[j], bbox=dict(facecolor='white', alpha=0.6, edgecolor='white', boxstyle='square,pad=0.3'), zorder=10)

# adjust_text(
#     visit_labels,
#     ax=plt.gca(),
#     only_move={'text': 'y'}#,
#     # force_text=(0.5, 1.0),
#     # force_static=(0.5, 0.5),
#     # expand=(1.2, 1.4),
#     # arrowprops=dict(arrowstyle='-', color='grey', lw=0.8)
# )

plt.xlabel(r"Time ($BJD_{TBD} - 2450000$)")

if filter == None:
    wavelength = " bolometric"
elif filter == 'F1280W':
    wavelength = " at 12.8 μm"
elif filter == 'F1500W':
    wavelength = " at 15 μm"

if unit == 'ppm':
    plt.ylabel(r"$F_{planet}/F_{star}$ (ppm)" + wavelength)
else:
    plt.ylabel(r"$F_{star}+F_{planet}$ (mJy)" + wavelength)

# if filter == None:  # No title for article figures
#     plt.title("JWST Observations over the phase curves of TRAPPIST-1 planets with bolometric fluxes from Oct 2022 to Dec 2024")
# else:
#     if redistribution == 1:
#         plt.title("JWST Observations over the phase curves of TRAPPIST-1 planets with atmospheres with MIRI "+filter+" filter using the "+model.upper()+" model from Oct 2022 to Dec 2024")
#     elif comparison:
#         plt.title("JWST Observations over the phase curves of TRAPPIST-1 planets with and without thick atmospheres with MIRI "+filter+" filter using the "+model.upper()+" model from Oct 2022 to Dec 2024")
#     else:
#         plt.title("JWST Observations over the phase curves of TRAPPIST-1 planets as bare rocks with MIRI "+filter+" filter using the "+model.upper()+" model from Oct 2022 to Dec 2024")

plt.legend(loc='lower right', ncol = 2)
plt.grid()

if save_plots:
    if filter == None:
        plt.savefig(Code_files_DIR/"JWST_Obs_plots/JWST_Obs_phase_curves_"+planets+"_bolometric_Oct2022-Dec2024.pdf", bbox_inches='tight')
    else:
        if plot_obs_points and comparison:
            # plt.savefig("Comparisons_obs_JWST/comparison_obs_"+planets+"_"+filter+"_"+model+"_Oct2022-Dec2024.pdf", bbox_inches='tight')
            output_path = Code_files_DIR / "Article_figures" / f"comparison_obs_{planets}_{filter}_{model}_Oct2022-Dec2024.pdf"
            plt.savefig(output_path, bbox_inches='tight') # For article
        elif redistribution == 1:
            plt.savefig(Code_files_DIR / "JWST_Obs_plots" / f"JWST_Obs_phase_curves_{planets}_atm_{filter}_{model}_{unit}_Oct2022-Dec2024.pdf", bbox_inches='tight')
        elif comparison:
            # plt.savefig("Comparisons_bare_rock_atm/comparison_"+planets+"_"+filter+"_"+model+"_"+unit+"_Oct2022-Dec2024.pdf", bbox_inches='tight')
            plt.savefig(Code_files_DIR / "Article_figures" / f"comparison_{planets}_{filter}_{model}_{unit}_Oct2022-Dec2024.pdf", bbox_inches='tight') # For article
        else:
            plt.savefig(Code_files_DIR / "JWST_Obs_plots" / f"JWST_Obs_phase_curves_{planets}_{filter}_{model}_{unit}_Oct2022-Dec2024.pdf", bbox_inches='tight')

lines = plt.gca().get_lines()
texts = plt.gca().texts
ax_orig = plt.gca()

if show_plots:
    plt.show()



# Close-up on the observations

if filter == 'F1500W' and plot_obs_points:
    xlims = [(9879,9920),(10270,10275)] # Values found after looking at the overall plot
elif filter == 'F1280W' and plot_obs_points:
    xlims = [(10130,10150),(10610,10651)]
else:
    xlims = [(9879,9920),(10130,10150),(10270,10275),(10610,10651)] # Values found after looking at the first plot
widths = [xmax-xmin for (xmin, xmax) in xlims]
fig = plt.figure()
gs = gridspec.GridSpec(1, len(xlims), width_ratios=widths, wspace=0.05)

axes = []
for i in range(len(xlims)):
    if i == 0:
        ax = fig.add_subplot(gs[i])
    else:
        ax = fig.add_subplot(gs[i], sharey=axes[0])
    axes.append(ax)

for i, (ax, (xmin, xmax)) in enumerate(zip(axes, xlims)):
    for line in lines:
        x_data = line.get_xdata()
        y_data = line.get_ydata()
        mask = (x_data >= xmin) & (x_data <= xmax)
        ax.plot(x_data[mask], y_data[mask],color=line.get_color(), linewidth=line.get_linewidth(), linestyle=line.get_linestyle(),label=line.get_label())

    
    if plot_obs_points:
        for (x, y, err, fmt) in errorbar_data:
            if xmin <= x <= xmax:
                ax.errorbar(x, y, yerr=err, **fmt)

    for txt in texts:
        x_txt, y_txt = txt.get_position()
        if xmin <= x_txt <= xmax:
            ax.text(x_txt, y_txt, txt.get_text(), fontsize=txt.get_fontsize(), fontstyle=txt.get_fontstyle(), ha='center', va='bottom', color=txt.get_color(), bbox=dict(facecolor='white', alpha=0.6, edgecolor='white', boxstyle='square,pad=0.3'), zorder=10)

    ax.set_xlim(xmin, xmax)
    ax.xaxis.set_major_locator(MultipleLocator(5))
    ax.ticklabel_format(style='plain', axis='x',useOffset=False)
    ax.xaxis.set_major_formatter(plt.FormatStrFormatter('%d'))
    ax.spines['left'].set_visible(i == 0)
    ax.spines['right'].set_visible(i == len(axes) - 1)
    ax.tick_params(labelleft=False, left=False, labelrotation=45)
    ax.grid(True)
axes[0].tick_params(labelleft=True, left=True)

ysticks = axes[0].get_yticks()
for ax in axes[1:]:
    ax.set_yticks(ysticks)

d = .015
for i in range(len(axes)-1):
    # kwargs = dict(transform=axes[i].transAxes, color='k', clip_on=False)
    # axes[i].plot((1-d, 1+d), (-d, +d), **kwargs)
    # axes[i].plot((1-d, 1+d), (1-d, 1+d), **kwargs)

    # kwargs.update(transform=axes[i+1].transAxes)
    # axes[i+1].plot((-d, +d), (-d, +d), **kwargs)
    # axes[i+1].plot((-d, +d), (1-d, 1+d), **kwargs)

    # --- Pour le bord droit de l'axe de gauche ---
    bbox_i = axes[i].get_position()
    ratio_i = bbox_i.height / bbox_i.width
    
    # On maintient un dy constant, on ajuste dx selon la largeur réelle de l'axe
    dy = d
    dx_i = d * ratio_i
    
    kwargs = dict(transform=axes[i].transAxes, color='k', clip_on=False)
    axes[i].plot((1 - dx_i, 1 + dx_i), (-dy, +dy), **kwargs)
    axes[i].plot((1 - dx_i, 1 + dx_i), (1 - dy, 1 + dy), **kwargs)

    # --- Pour le bord gauche de l'axe de droite suivant ---
    bbox_next = axes[i+1].get_position()
    ratio_next = bbox_next.height / bbox_next.width
    
    dx_next = d * ratio_next
    
    kwargs.update(transform=axes[i+1].transAxes)
    axes[i+1].plot((-dx_next, +dx_next), (-dy, +dy), **kwargs)
    axes[i+1].plot((-dx_next, +dx_next), (1 - dy, 1 + dy), **kwargs)

    # bbox = axes[i].get_position()
    # ratio = bbox.height / bbox.width

    # dx = d
    # dy = d * ratio

    # kwargs = dict(transform=axes[i].transAxes,
    #               color='k',
    #               clip_on=False)

    # axes[i].plot((1-dx, 1+dx), (-dy, +dy), **kwargs)
    # axes[i].plot((1-dx, 1+dx), (1-dy, 1+dy), **kwargs)

    # bbox = axes[i+1].get_position()
    # ratio = bbox.height / bbox.width

    # dx = d
    # dy = d * ratio

    # kwargs = dict(transform=axes[i+1].transAxes,
    #               color='k',
    #               clip_on=False)

    # axes[i+1].plot((-dx, +dx), (-dy, +dy), **kwargs)
    # axes[i+1].plot((-dx, +dx), (1-dy, 1+dy), **kwargs)

# Add dummy points for errorbar legend entries
# if plot_obs_points:
#     for (_, _, _, fmt) in errorbar_data:
#         label = fmt.get("label")
#         if label:  # only once per label
#             axes[0].plot([], [], fmt['fmt'], color=fmt['color'], label=label)
#             fmt["label"] = None  # prevent duplicates


# handles, labels = axes[0].get_legend_handles_labels()

handles, labels = [], []
for ax in axes:
    h, l = ax.get_legend_handles_labels()
    for handle, label in zip(h, l):
        if label not in labels and not label.startswith('_'):
            handles.append(handle)
            labels.append(label)

if plot_obs_points == False:
    fig.legend(handles, labels, loc='upper right',  ncols = 2)
else:
    fig.legend(handles, labels, ncols = 2)

fig.text(0.5, 0.01, r"Time ($BJD_{TBD} - 2450000$)", ha="center")
if unit == 'ppm':
    fig.text(0.05, 0.5, r"$F_{p}/F_{s}$ (ppm)" + wavelength, va="center", rotation="vertical")
else:
    fig.text(0.05, 0.5, r"$F_{s}+F_{p}$ (mJy)" + wavelength, va="center", rotation="vertical")
plt.subplots_adjust(wspace=0.05)

# if filter == None: # No title for article figures
#     plt.suptitle("Close-up on JWST Observations over the phase curves of TRAPPIST-1 planets\n with bolometric fluxes from Oct 2022 to Dec 2024", fontsize=20)
# else:
#     if redistribution == 1:
#         plt.suptitle("Close-up on JWST Observations over the phase curves of TRAPPIST-1 planets\n with atmospheres with MIRI "+filter+" filter using the "+model.upper()+" model from Oct 2022 to Dec 2024", fontsize=20)
#     elif comparison:
#         plt.suptitle("Close-up on JWST Observations over the phase curves of TRAPPIST-1 planets\n with and without thick atmospheres with MIRI "+filter+" filter using the "+model.upper()+" model from Oct 2022 to Dec 2024")
#     else:
#         plt.suptitle("Close-up on JWST Observations over the phase curves of TRAPPIST-1 planets\n as bare rocks with MIRI "+filter+" filter using the "+model.upper()+" model from Oct 2022 to Dec 2024", fontsize=20)

# plt.tight_layout(rect=[0.05, 0.05, 1, 0.93])

if save_plots:
    if filter == None:
        plt.savefig(Code_files_DIR/"JWST_Obs_plots/JWST_Obs_phase_curves_"+planets+"_bolometric_Oct2022-Dec2024_zoom.pdf", bbox_inches='tight')
    else:
        if plot_obs_points and comparison:
            # plt.savefig("Comparisons_obs_JWST/comparison_obs_"+planets+"_"+filter+"_"+model+"_Oct2022-Dec2024_zoom.pdf", bbox_inches='tight')
            output_path = Code_files_DIR / "Article_figures" / f"comparison_obs_{planets}_{filter}_{model}_Oct2022-Dec2024_zoom.pdf"
            plt.savefig(output_path, bbox_inches='tight') # For article
        elif redistribution == 1:
            plt.savefig(Code_files_DIR / "JWST_Obs_plots" / f"JWST_Obs_phase_curves_{planets}_atm_{filter}_{model}_{unit}_Oct2022-Dec2024_zoom.pdf", bbox_inches='tight')
        elif comparison:
            # plt.savefig("Comparisons_bare_rock_atm/comparison_"+planets+"_"+filter+"_"+model+"_"+unit+"_Oct2022-Dec2024_zoom.pdf", bbox_inches='tight')
            plt.savefig(Code_files_DIR / "Article_figures" / f"comparison_{planets}_{filter}_{model}_{unit}_Oct2022-Dec2024_zoom.pdf", bbox_inches='tight') # For article
        else:
            plt.savefig(Code_files_DIR / "JWST_Obs_plots" / f"JWST_Obs_phase_curves_{planets}_{filter}_{model}_{unit}_Oct2022-Dec2024_zoom.pdf", bbox_inches='tight')

if show_plots:
    plt.show()