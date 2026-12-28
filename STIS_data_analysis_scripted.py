# disable all imported packages' loggers
import logging
logging.root.manager.loggerDict = {}


# #################################flake-8-check################################
# enable PEP8 checker for this notebook
# %load_ext pycodestyle_magic
# %flake8_on --ignore E261,E501,W291,W293

# only allow the checker to throw warnings when there's a violation
logging.getLogger('flake8').setLevel('ERROR')
logging.getLogger('stpipe').setLevel('ERROR')


# #################################flake-8-check################################
from astropy.io import fits
import astropy.units as u
from astroquery.mast import Observations
import glob
import matplotlib.pyplot as plt
import matplotlib.pylab as pylab
import numpy as np
import os
from pathlib import Path
from rocky_worlds_utils.hst import tools, stis_analysis, time_series, lya, spectrum
import stistools
import shutil
import subprocess
import sys

# %matplotlib inline
pylab.rcParams['figure.figsize'] = 15.0, 9.0
pylab.rcParams['font.size'] = 18

# CRDS configuration: the calibration reference files used by CALSTIS are
# downloaded from CRDS into CRDS_PATH, and `oref` points to the STIS references
os.environ.setdefault('CRDS_SERVER_URL', 'https://hst-crds.stsci.edu')
os.environ.setdefault('CRDS_PATH', str(Path('./crds_cache').resolve()))
os.environ['oref'] = os.path.join(os.environ['CRDS_PATH'], 'references',
                                  'hst', 'stis') + os.sep


# #################################flake-8-check################################
def consolidate_files(data_path):
    '''
    Consolidate all files to single directory.
    ---------------
    Input:
    str data_path : ./mastDownload/HST folders paths; files to be moved here
    ---------------
    Output:
    None. Files moved to data_path. ./mastDownload/HST directory is deleted.
    '''
    # The path to all obs_id folders
    mast_path = f"{data_path}/mastDownload/HST/"

    try:
        # Check if mastDownload exists
        if not os.path.exists(mast_path):
            print(f"Directory {mast_path} doesn't exist.")
            return

        # Get a list of the obs_id paths in mastDownload
        obs_id_dirs = os.listdir(mast_path)

        # Iterate through each obs_id folder and move the files
        for obs_id in obs_id_dirs:
            obs_id_path = os.path.join(mast_path, obs_id)
            files = glob.glob(obs_id_path + "/*fits")

            for file in files:
                file_path = Path(file)
                new_path = data_path / file_path.name
                shutil.move(file, new_path)

        # Now we can remove the mastDownload directory
        if os.path.exists(mast_path):
            shutil.rmtree(f"{data_path}/mastDownload")

    except Exception as e:
        print(f"An error occurred: {e}")


# #################################flake-8-check################################
target_name = 'GJ 3929'
search_radius = 10 * u.arcsec
data_query = Observations.query_criteria(objectname=target_name,
                                         radius=search_radius,
                                         proposal_id="17904",
                                         instrument_name="STIS")


# #################################flake-8-check################################
mast_products = Observations.get_product_list(
    data_query
)

data_folder = "./example_data/"

_ = Observations.download_products(
    mast_products,
    download_dir=data_folder,
    project='CALSTIS'
)


# #################################flake-8-check################################
consolidate_files(Path(data_folder))


# #################################flake-8-check################################
data_files = []
for suffix in ['raw', 'flt', 'tag', 'wav']:
    data_files += sorted(glob.glob(f"{data_folder}*_{suffix}.fits"))

_ = subprocess.run([sys.executable, '-m', 'crds.bestrefs',
                    '--files', *data_files,
                    '--sync-references=1', '--update-bestrefs'],
                   check=True)


# #################################flake-8-check################################
prefix = './example_data/'
flt_files = glob.glob(prefix + '*_flt.fits')

print('dataset\t\t detector\t grating\t cenwave')
for f in flt_files:
    header = fits.getheader(f, ext=0)
    print(header['ROOTNAME'] + '\t', header['DETECTOR'] + '\t', header['OPT_ELEM'] + '\t\t', header['CENWAVE'])


# #################################flake-8-check################################
datasets = ['ofkb08020', 'ofkb06010']

n_orbits = len(datasets)
fig, ax = plt.subplots(ncols=n_orbits, nrows=1, sharey=True)

for i in range(n_orbits):
    data = fits.getdata(prefix + datasets[i] + '_flt.fits')
    ax[i].imshow(data, origin='lower', vmin=0, vmax=5)
    ax[i].annotate(xy=(600, 950), text=datasets[i], color='white')
    ax[i].set_xlabel('Dipersion pixel')
    if i == 0:
        ax[i].set_ylabel('Cross-dispersion pixel')
plt.tight_layout()


# #################################flake-8-check################################
extract_width = 15
a2center = 193
bg_size = 7
bg_offset = 30

ax = plt.subplot()

data = fits.getdata(prefix + datasets[0] + '_flt.fits')
ax.imshow(data, origin='lower', vmin=0, vmax=5)
ax.annotate(xy=(600, 950), text=datasets[0], color='white')
ax.set_xlabel('Dipersion pixel')
ax.set_ylabel('Cross-dispersion pixel')
ax.set_ylim(a2center - 100, a2center + 100)
ax.set_xlim(250, 500)
ax.axhspan(ymin=a2center - extract_width/2, # Extraction window
           ymax=a2center + extract_width/2, color='C3', alpha=0.3, label='Extraction')
ax.axhspan(ymin=a2center - bg_offset - bg_size/2, # Background 1 window
           ymax=a2center - bg_offset + bg_size/2, color='C4', alpha=0.3, label='Background')
ax.axhspan(ymin=a2center + bg_offset - bg_size/2, # Background 2 window
           ymax=a2center + bg_offset + bg_size/2, color='C4', alpha=0.3)
plt.tight_layout()
plt.legend()


# #################################flake-8-check################################
stis_analysis.extract(dataset=datasets[0],
                      prefix=prefix,
                      output_dir=prefix,
                      a2center=a2center,
                      extraction_size=extract_width,
                      background1_size=bg_size,
                      background2_size=bg_size,
                      background1_offset=bg_offset,
                      background2_offset=bg_offset,
                      overwrite=True)


# #################################flake-8-check################################
ax = plt.subplot()

dataset = datasets[0]

data = fits.getdata(prefix + dataset + '_flt.fits')

data_x1d = fits.getdata(prefix + dataset + '_x1d.fits')
trace = data_x1d['EXTRLOCY'][0]

ax.imshow(data, origin='lower', vmin=0, vmax=5, aspect='auto')
ax.plot(trace, color='C2', lw=2)
ax.fill_between(x=np.arange(0, 1024, 1),
                y1=trace-extract_width/2,
                y2=trace+extract_width/2,
                color='C3', alpha=0.3, label='Extraction')
ax.annotate(xy=(600, 950), text=dataset, color='white')
ax.set_xlabel('Dipersion pixel')
ax.set_ylabel('Cross-dispersion pixel')
ax.set_ylim(a2center - 50, a2center + 50)
ax.set_xlim(350, 500)
ax.set_title(dataset)
ax.fill_between(x=np.arange(0, 1024, 1),
                y1=trace - bg_offset - bg_size/2,
                y2=trace - bg_offset + bg_size/2,
                color='C4', alpha=0.3, label='Background')
ax.fill_between(x=np.arange(0, 1024, 1),
                y1=trace + bg_offset - bg_size/2,
                y2=trace + bg_offset + bg_size/2,
                color='C4', alpha=0.3)
plt.tight_layout()
plt.legend()
# plt.savefig(visit_prefix + "quick_look/extraction.pdf")


# #################################flake-8-check################################
y_plot_scale = 1E-14
spec = fits.getdata(prefix + dataset + '_x1d.fits')
wl = spec['WAVELENGTH'][0]
f = spec['FLUX'][0]
err = spec['ERROR'][0]
plt.errorbar(wl, f / y_plot_scale, yerr=err / y_plot_scale, fmt='o', mec='white', ls='-', alpha=0.3, color='C'+str(i))
plt.plot(wl, f / y_plot_scale, lw='2', color='C'+str(i), label=dataset)
plt.xlabel(r'Wavelength [${\rm \AA}$]')
plt.ylabel(r'Flux density [$\times 10^{%i}$ erg s$^{-1}$ cm$^{-2}$ ${\rm \AA}^{-1}$]' % int((np.log10(y_plot_scale))))
plt.xlim(1210, 1220)
plt.ylim(-0.1, 2.1)

plt.legend()
plt.tight_layout()


# #################################flake-8-check################################
ax = plt.subplot()

dataset = datasets[1]

data = fits.getdata(prefix + dataset + '_flt.fits')

data_x1d = fits.getdata(prefix + dataset + '_x1d.fits')
trace = data_x1d['EXTRLOCY'][0]
a2center = data_x1d['A2CENTER'][0]

ax.imshow(data, origin='lower', vmin=0, vmax=5, aspect='auto')
ax.plot(trace, color='C2', lw=2)
ax.fill_between(x=np.arange(0, 1024, 1),
                y1=trace-extract_width/2,
                y2=trace+extract_width/2,
                color='C3', alpha=0.3, label='Extraction')
ax.annotate(xy=(600, 950), text=dataset, color='white')
ax.set_xlabel('Dipersion pixel')
ax.set_ylabel('Cross-dispersion pixel')
ax.set_ylim(a2center - 50, a2center + 50)
ax.set_xlim(650, 900)
ax.set_title(dataset)
ax.fill_between(x=np.arange(0, 1024, 1),
                y1=trace - bg_offset - bg_size/2,
                y2=trace - bg_offset + bg_size/2,
                color='C4', alpha=0.3, label='Background')
ax.fill_between(x=np.arange(0, 1024, 1),
                y1=trace + bg_offset - bg_size/2,
                y2=trace + bg_offset + bg_size/2,
                color='C4', alpha=0.3)
plt.tight_layout()
plt.legend()
# plt.savefig(visit_prefix + "quick_look/extraction.pdf")


# #################################flake-8-check################################
y_plot_scale = 1E-15
spec = fits.getdata(prefix + dataset + '_x1d.fits')
wl = spec['WAVELENGTH'][0]
f = spec['FLUX'][0]
err = spec['ERROR'][0]
plt.errorbar(wl, f / y_plot_scale, yerr=err / y_plot_scale, fmt='o', mec='white', ls='-', alpha=0.3, color='C'+str(i))
plt.plot(wl, f / y_plot_scale, lw='2', color='C'+str(i), label=dataset)
plt.xlabel(r'Wavelength [${\rm \AA}$]')
plt.ylabel(r'Flux density [$\times 10^{%i}$ erg s$^{-1}$ cm$^{-2}$ ${\rm \AA}^{-1}$]' % int((np.log10(y_plot_scale))))
plt.ylim(-0.1, 2.1)

plt.legend()
plt.tight_layout()


# #################################flake-8-check################################
# setup data paths
sci_file = "ofkb56030" # the science file

# Confirm that the flat file is indeed the associated fringe flat for odvkl3050
print("Associated Fringe Flat: " + fits.getheader(prefix + f"{sci_file}_raw.fits", 0)['FRNGFLAT'])
print("Observing Mode: " + fits.getheader(prefix + f"{sci_file}_raw.fits", 0)['OPT_ELEM'])


# #################################flake-8-check################################
data_query = Observations.query_criteria(obs_id='OFKB56040')
mast_products = Observations.get_product_list(data_query)
Observations.download_products(
    mast_products,
    download_dir=prefix,
    project='CALSTIS'
)


# #################################flake-8-check################################
consolidate_files(Path(data_folder))


# #################################flake-8-check################################
flat_file = "ofkb56040" # the associated fringe flat

stistools.defringe.normspflat(prefix + f"{flat_file}_raw.fits",
                              prefix + f"{flat_file}_nsp.fits", do_cal=True,
                              wavecal=prefix + f"{sci_file}_wav.fits")


# #################################flake-8-check################################
# Flatten the blue end of the flat-field image [ONLY FOR G750L]
with fits.open(prefix + f"{flat_file}_nsp.fits", mode='update') as hdulist:
    hdulist[1].data[:, :250] = 1


# #################################flake-8-check################################
stistools.defringe.mkfringeflat(prefix + f"{sci_file}_flt.fits", prefix + f"{flat_file}_nsp.fits",
                                prefix + f"{flat_file}_frr.fits", beg_shift=-0.5, end_shift=2, shift_step=0.1,
                                beg_scale=0.8, end_scale=1.7, scale_step=0.04)


# #################################flake-8-check################################
stistools.defringe.defringe(prefix + f"{sci_file}_flt.fits", prefix + f"{flat_file}_frr.fits", overwrite=True)


# #################################flake-8-check################################
stistools.x1d.x1d(prefix + f"{sci_file}_drj.fits")


# #################################flake-8-check################################
data_original = fits.getdata(prefix + f"{sci_file}_x1d.fits")
wl = data_original['WAVELENGTH'][0]
f = data_original['FLUX'][0]
plt.plot(wl, f, label=r'Original x1d')

data = fits.getdata(prefix + f"{sci_file}_drj_x1d.fits")
wl = data['WAVELENGTH'][0]
f = data['FLUX'][0]
plt.plot(wl, f, label=r'De-fringed x1d')
plt.xlabel(r'Wavelength [${\rm \AA}$]')
plt.ylabel(r'Flux density [erg s$^{-1}$ cm$^{-2}$ ${\rm \AA}^{-1}$]')
plt.legend()
plt.tight_layout()


# #################################flake-8-check################################
def interpolate_outliers(x, method="iqr", thresh=1.5):
    x = np.asarray(x, dtype=float)
    n = len(x)
    indices = np.arange(n)

    # --- Step 1: detect outliers ---
    if method == "iqr":
        q1 = np.percentile(x, 25)
        q3 = np.percentile(x, 75)
        iqr = q3 - q1
        lower = q1 - thresh * iqr
        upper = q3 + thresh * iqr
        mask = (x >= lower) & (x <= upper)
    elif method == "zscore":
        z = (x - np.mean(x)) / np.std(x)
        mask = np.abs(z) < thresh
    else:
        raise ValueError("method must be 'iqr' or 'zscore'")

    # --- Step 2: interpolate bad values ---
    good_idx = indices[mask]
    bad_idx = indices[~mask]

    # edge case: if too few good points
    if len(good_idx) < 2:
        return x.copy()

    x_interp = x.copy()
    x_interp[~mask] = np.interp(bad_idx, good_idx, x[mask])

    return x_interp


def correct_bad_pixel(wavelength_array, flux_array, wavelength_correction, correction_window=20):
    '''
    Correct bad pixel from a spectrum defined by a wavelength-dependent flux.
    ---------------
    Input:
    np.ndarray wavelength_array : Array of wavelength values
    np.ndarray flux_array : Array of flux values
    float wavelength_correction : Value of the wavelength where the bad pixel is located; can be an approximate value, does not need to be exact.
    int correction_window : Search window in unit of pixels where the outlier pixel is located, centered on the value of `wavelength_correction`
    ---------------
    Output:
    np.ndarray corrected_flux_array : Array of corrected flux values
    '''
    corrected_flux_array = np.copy(flux_array)
    ind = tools.nearest_index(wavelength_array, wavelength_correction)
    ind_window = [ind - correction_window // 2, ind + correction_window // 2]
    f_section = corrected_flux_array[ind_window[0]:ind_window[1] + 1]
    f_section_interp = interpolate_outliers(f_section, thresh=1.0)
    corrected_flux_array[ind_window[0]:ind_window[1] + 1] = f_section_interp
    return corrected_flux_array


# #################################flake-8-check################################
data = fits.getdata(prefix + f"{sci_file}_drj_x1d.fits")
wl = data['WAVELENGTH'][0]
f = data['FLUX'][0]
plt.plot(wl, f, label=r'De-fringed x1d')
plt.xlim(9800, 10000)
plt.xlabel(r'Wavelength [${\rm \AA}$]')
plt.ylabel(r'Flux density [erg s$^{-1}$ cm$^{-2}$ ${\rm \AA}^{-1}$]')
plt.legend()
plt.tight_layout()


# #################################flake-8-check################################
corrected_f = correct_bad_pixel(wl, f, 9895)
plt.plot(wl, f, label=r'Before bad-pixel correction', lw=4, ls='--', alpha=0.5)
plt.plot(wl, corrected_f, label=r'After bad-pixel correction', color='C3')
plt.xlabel(r'Wavelength [${\rm \AA}$]')
plt.ylabel(r'Flux density [erg s$^{-1}$ cm$^{-2}$ ${\rm \AA}^{-1}$]')
plt.legend()
plt.tight_layout()


# #################################flake-8-check################################
with fits.open(prefix + f"{sci_file}_drj_x1d.fits", mode='update') as hdu:
    data = hdu[1].data
    data['FLUX'][0] = corrected_f


# #################################flake-8-check################################
time_resolution = 60  # unit of seconds
output_dir = './example_data/timeseries/'
dataset = 'ofkb08020'

stis_analysis.timetag_split(dataset,
                            prefix,
                            output_dir=output_dir,
                            temporal_resolution=time_resolution,
                            overwrite=True)


# #################################flake-8-check################################
y_plot_scale = 1E-14
spec = fits.getdata(prefix + dataset + '_x1d.fits')
header = fits.getheader(prefix + dataset + '_x1d.fits', ext=0)
wl = spec['WAVELENGTH'].ravel()
f = spec['FLUX'].ravel()
err = spec['ERROR'].ravel()
plt.errorbar(wl, f / y_plot_scale, yerr=err / y_plot_scale, fmt='o', mec='white', ls='-', color='C0', alpha=0.3)
plt.plot(wl, f / y_plot_scale, lw='2', color='C0', label=dataset)
plt.xlabel(r'Wavelength [${\rm \AA}$]')
plt.ylabel(r'Flux density [$\times 10^{%i}$ erg s$^{-1}$ cm$^{-2}$ ${\rm \AA}^{-1}$]' % int((np.log10(y_plot_scale))))
plt.xlim(1210, 1220)
plt.ylim(-0.1, 2.1)

# From a visual inspection, it seems that most of the stellar Lya flux is located within 1215.7 and 1217.5 Angstrom
plt.axvspan(xmin=1215.7, xmax=1217.5, color='C3', alpha=0.1)
# There is also some emission flux near 1218, but that is the OV line and we are not interested in it for this example.

plt.legend()
plt.tight_layout()


# #################################flake-8-check################################
wavelength_range = np.array([
    [1215.7, 1217.5],
    # You can insert more ranges here
])

for wl_range in wavelength_range:  # Iterate over the number of wavelength ranges
    time, flux, flux_error, net, net_error = time_series.generate_light_curve(
        dataset,
        prefix=output_dir,
        wavelength_range=wl_range
    )
    plt.errorbar(time[i], flux[i], yerr=flux_error[i], color='C{}'.format(i), fmt='o', label='[{}, {}] Å'.format(str(wl_range[0]), str(wl_range[1])))
plt.legend()
plt.xlabel('Time (MJD)')
plt.ylabel(r'Flux (erg s$^{-1}$ cm$^{-2}$)')


# #################################flake-8-check################################
stis_analysis.extract(dataset='ofkb08030',
                      prefix=prefix,
                      output_dir=prefix,
                      a2center=a2center,
                      extraction_size=extract_width,
                      background1_size=bg_size,
                      background2_size=bg_size,
                      background1_offset=bg_offset,
                      background2_offset=bg_offset,
                      overwrite=True)


# #################################flake-8-check################################
datasets = ['ofkb08020', 'ofkb08030']
n_orbits = len(datasets)

y_plot_scale = 1E-14
# Co-addition is calculated using the following line of code
co_add_spec = spectrum.coadd_first_order(datasets, prefix)
plt.errorbar(co_add_spec['wavelength'],
             co_add_spec['flux'] / y_plot_scale,
             yerr=co_add_spec['uncertainty'] / y_plot_scale,
             fmt='o', color='C3',
             lw=2, mec='white')

# It is also useful to identify the region with strong geocoronal contamination
# From a visual inspection of the gross counts in comparison with net counts, we
# identify the wavelength range with strong contamination as [1215.3, 1215.8] Angstrom
# Let's block this range with a white span
plt.axvspan(xmin=1215.3, xmax=1215.8, color='white', zorder=3)

plt.xlabel(r'Wavelength [${\rm \AA}$]')
plt.ylabel(r'Flux density [$\times 10^{%i}$ erg s$^{-1}$ cm$^{-2}$ ${\rm \AA}^{-1}$]' % int((np.log10(y_plot_scale))))
plt.xlim(1210, 1220)
plt.ylim(-0.1, 2.1)


# #################################flake-8-check################################
# We shall model wavelengths between 1210 and 1220 only, in an array length of 999.
wavelength = np.linspace(1210, 1220, 999)

# Stellar parameters
star_velocity = 10.14  # km/s
log_lorentzian_amplitude = -14.1  # flam
lorentzian_width = 50  # km/s
gaussian_width = 150  # km/s
self_absorption_parameter = 0

# ISM parameters
n_hi = 18.35  # cm^-2
temp = 2000  # K
ism_los_velocity = -25. # km/s
ism_turb_velocity = 0

# Calculate models for the observed Lya profile (convolved with the instrumental line spread function, or LSF),
# the observable Lya profile (without convolving with the LSF), the intrinsic profile (without ISM absorption)
# and the ISM absorption profile
lya_profile, observable_lya_profile, intrinsic_profile, ism_absorption_profile = lya.observed_lya_profile(
    grating='G140M',
    aperture='52x0.2',
    wavelength=wavelength,
    star_log_lorentzian_amplitude=log_lorentzian_amplitude,
    star_lorentzian_width=lorentzian_width,
    star_gaussian_width=gaussian_width,
    ism_log_h1_column_density=n_hi,
    ism_gas_temperature=temp,
    star_velocity=star_velocity,
    star_self_absorption_parameter=self_absorption_parameter,
    ism_turbulence_velocity=ism_turb_velocity,
    ism_los_velocity=ism_los_velocity,
    return_all_profiles=True
)

plt.plot(wavelength, lya_profile / y_plot_scale, color='k', lw=3, alpha=0.7, label='Observation model', zorder=4)
plt.plot(wavelength, intrinsic_profile / y_plot_scale, color='k', ls='--', lw=3, alpha=0.7, label='Intrinsic Lya profile', zorder=4)
plt.errorbar(co_add_spec['wavelength'],
             co_add_spec['flux'] / y_plot_scale,
             yerr=co_add_spec['uncertainty'] / y_plot_scale,
             fmt='o', color='C3',
             lw=2, mec='white')

plt.xlabel(r'Wavelength [${\rm \AA}$]')
plt.ylabel(r'Flux density [$\times 10^{%i}$ erg s$^{-1}$ cm$^{-2}$ ${\rm \AA}^{-1}$]' % int((np.log10(y_plot_scale))))
plt.xlim(1210, 1220)
plt.ylim(-0.1, 2.1)
plt.legend()
plt.title('GJ 3929, "by-eye" fit')
plt.tight_layout()


# #################################flake-8-check################################
