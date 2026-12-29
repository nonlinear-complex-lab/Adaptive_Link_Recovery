# Policy, solver code, Gaussian standard deviation of each measurement, minimum speed.
eps=1.e-5
arms=[
    ('C',0,0.,0.),('H',1,0.,0.),('O',2,0.,0.),
    ('lag',3,0.,eps),('s1',3,1.e-6,eps),('s10',3,1.e-5,eps),
    ('s30',3,3.e-5,eps),('s100',3,1.e-4,eps)
]
