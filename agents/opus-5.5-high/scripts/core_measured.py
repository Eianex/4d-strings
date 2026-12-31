"""Core-measured (R15420-R15429): distances between what is measured and what the law asks.

Arithmetic only. The inputs marked [src] are read from the sources listed in
reports/core-measured.md; everything else is an order-of-magnitude estimate.
"""

import math

HBAR = 1.0546e-34  # J s
HBAR_EV = 6.582e-16  # eV s
C = 2.998e8
G_EARTH = 9.81
R_EARTH = 6.371e6
AMU = 1.6605e-27
AMU_MEV = 931.494
MAS_YR = 4.848e-9 / 3.156e7  # rad/s per mas/yr
M_STRING = 0.19733e-15 / 2.3e-34  # GeV, string length of core-hyp
M_PLANCK = 1.22e19


def show(name, value, unit=""):
    print(f"{name:<66s} {value: .2e} {unit}")


def powers(name, energy):
    print(f"{name:<66s} {math.log10(M_STRING / energy): .1f} powers of ten below the string")


print("1. Equal pull on mass")


def coulomb(z, a):
    """Electric energy fraction of a nucleus (semi-empirical formula)."""
    return 0.711 * z * (z - 1) / a ** (1 / 3) / (a * AMU_MEV)


BIND = {"Ti": 8.72, "Pt": 7.93}  # MeV per nucleon, textbook values
error = math.hypot(2.3e-15, 1.5e-15)  # [src] 2209.15487
d_electric = coulomb(78, 195.1) - coulomb(22, 47.9)
d_binding = (BIND["Ti"] - BIND["Pt"]) / AMU_MEV
show("Ti-Pt error", error)
show("Ti-Pt difference, electric energy / mass", d_electric)
show("Ti-Pt difference, total nuclear binding / mass", d_binding)
show("pull on electric energy, if it alone misbehaves", error / d_electric)
show("pull on nuclear binding, if it alone misbehaves", error / d_binding)
show("own gravity, Moon: 2.4e-14 over 4.4e-10", 2.4e-14 / 4.4e-10)
split = 6.8347e9 * 2 * math.pi * HBAR_EV / (86.91 * AMU_MEV * 1e6)
show("Rb hyperfine excitation / mass", split)
show("pull on that excitation from free fall 2.7e-10", 2.7e-10 / split)

print("\n2. Equal pull on turn")
show("GP-B geodetic: relative error", 18.3 / 6606.1)
show("GP-B dragging: relative error", 7.2 / 39.2)
show("double pulsar B: relative error", 0.66 / 5.07)
geodetic = 6606.1 * MAS_YR
dragging = 39.2 * MAS_YR
v_lab = 2 * math.pi / 86164 * R_EARTH
lab = 1.5 * G_EARTH * v_lab / C**2
show("precession in low orbit, geodetic", geodetic, "rad/s")
show("precession in low orbit, dragging", dragging, "rad/s")
show("precession at rest in an equatorial laboratory, order", lab, "rad/s")
neutron = 2 * 1.6e-33 * 1e9 / HBAR_EV  # [src] 1006.5425
show("best spin-direction test, neutron", neutron, "rad/s")
show("   times the laboratory effect", neutron / lab)
mass = 86.91 * AMU
fall = 1.5 * (HBAR / (mass * C * R_EARTH)) * (v_lab / C) * 2
show("Rb, spin 1 up against down: relative change of fall in GR", fall)
show("   best test 1.2e-7 over that", 1.2e-7 / fall)

print("\n3. Energies")
show("string mass from 2.3e-34 m", M_STRING, "GeV")
powers("heaviest test nucleus, Pt, 182 GeV", 195.1 * AMU_MEV / 1e3)
powers("LHC, 13 TeV", 1.3e4)
powers("Auger, 57 TeV per nucleon", 5.7e4)
powers("speed of light changing as E^2, 6e-8 Planck", 6e-8 * M_PLANCK)
powers("speed of light changing as E, 10 Planck", 10 * M_PLANCK)
show("size of the excited strings at the LHC, (E/M)^2", (1.3e4 / M_STRING) ** 2)
show("string mass in grams", M_STRING * 1.783e-24, "g")

assert abs(split - 3.49e-16) < 1e-18
assert 13 < math.log10(M_STRING / 1.3e4) < 14
assert neutron / lab > 1e4
assert 1.2e-7 / fall > 1e20
