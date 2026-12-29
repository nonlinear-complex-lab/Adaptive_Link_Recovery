# Columns: policy, solver code, noise standard deviation (rad/time), speed threshold.
eps=1.e-5
arms=[
    ('C',0,0.,0.),
    ('H',1,0.,0.),
    ('oracle',2,0.,0.),
    ('local',3,0.,eps),
    ('third',3,eps/3,eps),
    ('one',3,eps,eps),
    ('three',3,3*eps,eps),
    ('adjusted',3,3*eps,9*eps),
]
