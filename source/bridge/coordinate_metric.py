"""Local inverse mass metric for distance coordinates, in inverse atomic mass units."""
import math
import numpy as np


def require(condition,message):
    if not condition:raise ValueError(message)


def scalar(value,lo,hi):
    return type(value) in (float,int) and lo<=value<=hi


def metric(options,isotope_mass=None):
    """Build the Wilson G matrix from a local geometry and optional clamped sites."""
    require(type(options)==dict and {'positionsA','massesU','coordinates'}<=options.keys()<=
            {'positionsA','massesU','coordinates','fixedAtoms','isotopeAtom'},
            'Supply positionsA, massesU, coordinates and optional fixedAtoms, isotopeAtom')
    masses=options['massesU']
    require(type(masses)==list and 2<=len(masses)<=4096 and
            all(scalar(v,.1,500.) for v in masses),'Use positive atomic masses in u')
    n=len(masses)
    positions=options['positionsA']
    require(type(positions)==list and len(positions)==n and
            all(type(row)==list and len(row)==3 and all(scalar(v,-1.e6,1.e6) for v in row)
                for row in positions),'Supply one position in Å for each mass')
    def site(i):
        require(type(i)==int and 1<=i<=n,'Use one-based atom indices')
        return i-1
    x=np.array(positions,dtype=float)
    mass=np.array(masses,dtype=float)
    fixed=options.get('fixedAtoms',[])
    require(type(fixed)==list,'fixedAtoms must be a list of indices')
    clamped=[site(i) for i in fixed]
    require(len(set(clamped))==len(clamped),'Repeated fixed site')
    warnings=['Local constant Wilson G at the supplied geometry. A path-dependent kinetic operator requires a varying metric and integration measure.']
    isotope=options.get('isotopeAtom')
    if isotope is not None:isite=site(isotope)
    if isotope_mass is not None:
        require(scalar(isotope_mass,.1,500.),'Use a positive isotope mass in u')
        if isotope is not None:mass[isite]=isotope_mass
        else:warnings.append('No isotopeAtom was selected. Masses are unchanged.')
    coordinates=options['coordinates']
    require(type(coordinates)==list and 1<=len(coordinates)<=2,'Define one or two distance combinations')
    d=len(coordinates)
    jac=np.zeros((d,n,3))
    values=[]
    for row,terms in enumerate(coordinates):
        require(type(terms)==list and 1<=len(terms)<=4096,'Specify [atom1, atom2, coefficient] terms')
        summands=[]
        for term in terms:
            require(type(term)==list and len(term)==3 and scalar(term[2],-1.e5,1.e5),
                    'Specify [atom1, atom2, coefficient] terms')
            a,b=site(term[0]),site(term[1])
            delta=x[a]-x[b]
            r=float(np.linalg.norm(delta))
            require(r>1.e-8,'Undefined distance derivative at coincident sites')
            gradient=term[2]*delta/r
            jac[row,a]+=gradient
            jac[row,b]-=gradient
            summands.append(r*term[2])
        values.append(math.fsum(summands))
    # Clamped coordinates have no velocity. Keep the unconstrained values.
    if clamped:jac[:,clamped]=0.
    if isotope is not None and not np.any(jac[:,isite]):
        warnings.append('The isotope site is fixed or has zero local derivative and cannot change the kinetic metric.')
    b=jac.reshape(d,-1)
    w=b/np.repeat(mass,3)
    g=w@b.T
    eig=np.linalg.eigvalsh(g)
    require(eig[0]>max(1.e-14,1.e-10*eig[-1]),
            'Singular or ill-conditioned coordinates. Check fixed atoms, redundant distances and the reference geometry.')
    condition=float(eig[-1]/eig[0])
    if condition>1.e5:warnings.append('The local metric is poorly conditioned. Check coordinate scaling.')
    inv=np.linalg.inv(g)
    # Minimum kinetic energy Cartesian tangent for a prescribed coordinate rate.
    tangent=w.T@inv
    residual=float(np.max(abs(b@tangent-np.eye(d))))
    return dict(format='aether.coordinate-metric.v1',inverseMass=g.tolist(),mass=inv.tolist(),
                valuesA=values,jacobian=b.tolist(),cartesianTangent=tangent.tolist(),
                massesU=mass.tolist(),fixedAtoms=fixed,isotopeAtom=isotope,conditionNumber=condition,
                inverseMassEigenvalues=eig.tolist(),tangentResidual=residual,warnings=warnings)
