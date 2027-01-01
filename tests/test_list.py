## Add your tests here: [foldername, .ini_filename]
tests = [
    # Electron-phonon matrix element tests (mode = elph)
    ['dft_qe/Si_bulk',             'test.ini'],
    ['dft_qe/Si_bulk_spin',        'test.ini'],
    ['dft_qe/hBN_bulk',            'test.ini'],
    ['dft_qe/Fe',                  'test.ini'],
    ['dft_qe/BP',                  'test.ini'],
    ['dft_qe/MoS2_SOC_2D',         'test.ini'],
    ['dft_qe/MoS2_SOC_2D_no_soc1', 'test.ini'],
    ['dft_qe/MoS2_SOC_2D_no_soc2', 'test.ini'],
    ['dft_qe/MoS2_SOC_2D_no_soc3', 'test.ini'],
    ['dft_qe/NiO_SOC_mag',         'test.ini'],

    # Fourier interpolation tests (mode = interpolation)
    # Only MoS2_SOC_2D is included among the MoS2 variants.
    ['dft_qe/Si_bulk',             'test_interp.ini'],
    ['dft_qe/Si_bulk_spin',        'test_interp.ini'],
    ['dft_qe/hBN_bulk',            'test_interp.ini'],
    ['dft_qe/Fe',                  'test_interp.ini'],
    ['dft_qe/BP',                  'test_interp.ini'],
    ['dft_qe/MoS2_SOC_2D',         'test_interp.ini'],
    ['dft_qe/NiO_SOC_mag',         'test_interp.ini'],
]
