"""Points read by eye from NASA TP-3355 Fig. 30-31 (p.94-95): complete aircraft with tip/wing missiles, untrimmed. About +/-3%."""

MACH = (1.6, 1.8, 2.0, 2.16)
F16C = dict(
    area=300.0,
    cla_per_deg=(0.068, 0.058, 0.052, 0.048),
    cdmin=(0.0508, 0.0500, 0.0487, 0.0480),
    ld_max=(4.6, 4.3, 4.1, 4.0),
    cm_cl_m16=-0.248,
)
FALCON21 = dict(
    area=630.0,
    cla_per_deg=(0.046, 0.039, 0.035, 0.032),
    cdmin=(0.0264, 0.0260, 0.0258, 0.0258),
    ld_max=(5.35, 5.0, 4.75, 4.55),
    cm_cl_m16=-0.141,
)
