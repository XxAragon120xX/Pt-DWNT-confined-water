"""Resume D_z y amplitudes de Fourier a 2.399 A de varias carpetas res_* de ptdwnt_analysis.py.
Uso: python resumen_tip4p.py res_V00_rep1 res_V00_rep2 ...
"""
import sys, json, numpy as np

Lz, period = 69.571, 2.399
rows = []
for d in sys.argv[1:]:
    s = json.load(open(f'{d}/summary.json'))
    w = s['diffusion']['H2O']
    lay = s.get('layer_resolved_Dz_H2O', {})
    H = np.load(f'{d}/rz_map_H2O.npy')
    r = np.arange(H.shape[0]) * 0.25 + 0.125
    amps = {}
    for lab, m in (('canal', r < 25), ('contacto', r > 19), ('nucleo', r < 15)):
        wgt = (2 * np.pi * r * 0.25)[m][:, None]
        p = (H[m] * wgt).sum(0); p = p / p.mean()
        F = np.abs(np.fft.rfft(p - 1)) * 2 / len(p)
        amps[lab] = 100 * F[int(round(Lz / period))]
    t_ps = s['n_frames'] * s['dt_frame_ps']
    rows.append((d, w['D_z'], w['D_3D_naive'], lay.get('contact layer', {}).get('D_z', np.nan),
                 lay.get('core', {}).get('D_z', np.nan), amps, t_ps))
    print(f"{d}: D_z={w['D_z']:.2f}  D_3D={w['D_3D_naive']:.2f}  D_z(contacto)={rows[-1][3]:.2f}  "
          f"D_z(nucleo)={rows[-1][4]:.2f}  amp2.399 canal/contacto/nucleo = "
          f"{amps['canal']:.2f}/{amps['contacto']:.2f}/{amps['nucleo']:.2f} %  ({t_ps:.0f} ps)")

if rows:
    Dz = np.array([x[1] for x in rows])
    sd = Dz.std(ddof=1) if len(Dz) > 1 else float('nan')
    print('\n=== PARA EL MANUSCRITO (TIP4P/2005) ===')
    print(f"[A]  D_z = {Dz.mean():.2f} ± {sd:.2f} x 1e-10 m2/s   (n = {len(Dz)})")
    print(f"Sampling: {len(Dz)} run(s) x {np.mean([x[6] for x in rows])/1000:.1f} ns")
    for lab in ('canal', 'contacto', 'nucleo'):
        a = np.array([x[5][lab] for x in rows])
        print(f"Amplitud a 2.399 A ({lab}): {a.mean():.2f} %")
    print(f"D_z contacto / nucleo: {np.nanmean([x[3] for x in rows]):.2f} / {np.nanmean([x[4] for x in rows]):.2f}")
