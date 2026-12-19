"""Reproduce the exact and spectral B46 uniform Wilson closure certificates."""
from opus_b46_affine_all import all_pairs, even_oscillator_certificate, level_filter
from opus_b46_marked_geometry import classify, marked_auts
from opus_b46_marked_map import samples
from opus_b46_odd_exponent import certify as certify_odd
from opus_b46_order4 import key_census, reduce4
from opus_b46_order8 import labels8, reduced
from opus_b46_order8_multi import compare
from opus_b46_order8_orbits import orbits, spectra
from opus_b46_order24_witness import compare as mixed_witness


def main():
    certify_odd()
    classify()
    marked_auts()
    even_oscillator_certificate()
    previous,_=reduce4(key_census())
    data=reduced(labels8())
    old={(x,2,ph) for x,ph,_col in previous}
    assert old <= set(data) and len(old)==256
    env=all_pairs()
    assert set(data) <= set(env)
    assert set(level_filter(env))==set(data)
    reps=orbits(data,previous)
    samples(set(data))
    compare(set(data))
    spectra(reps)
    mixed_witness()
    print('uniform B46 certificate passed',flush=True)


if __name__=='__main__':
    main()
