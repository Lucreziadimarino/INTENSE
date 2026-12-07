"""Analyze precomputed linear EEG PSDs saved as NumPy arrays.
Input files must contain a (frequencies, channels) array named 'spectra'.
"""
import argparse
import numpy as np
from peakfrequency import peak_frequency, reports_to_table


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('files', nargs='+', help='One NPZ file per subject')
    p.add_argument('--sr', type=float, required=True)
    p.add_argument('--nfft', type=int, required=True)
    p.add_argument('--band', nargs=2, type=float, default=(8, 13))
    p.add_argument('--channels', nargs='+', type=int)
    p.add_argument('--min-valid-channels', type=int, default=1)
    p.add_argument('--dc', action='store_true')
    args = p.parse_args()
    subjects = []
    for path in args.files:
        with np.load(path, allow_pickle=False) as data:
            subjects.append(data['spectra'])
    _, _, _, _, reports = peak_frequency(
        subjects, args.sr, args.nfft, args.band, 10, 2, 2,
        channels=args.channels, minValidChannels=args.min_valid_channels,
        DC=args.dc)
    table = reports_to_table(reports)
    table.insert(0, 'Subject', args.files)
    print(table.to_string(index=False))


if __name__ == '__main__':
    main()
