"""Small fixed-composition Gaussian process potential. Cartesian coordinates in Å."""
import argparse
import json
from pathlib import Path
import numpy as np


class Potential:
    """Training samples share a single atom order, charge, spin, method and PES."""
    def __init__(self, elements, geometries, energies, length_A=.25, noise_Ha=1e-6):
        self.elements = list(elements)
        self.i,self.j = np.triu_indices(len(elements),1)
        if not 2<=len(elements)<=128 or not 3<=len(energies)<=1024 or len(energies)!=len(geometries):
            raise ValueError("Use 2–128 atoms and 3–1024 training geometries")
        if not np.isfinite([length_A,noise_Ha]).all() or min(length_A,noise_Ha)<=0:
            raise ValueError("Supply positive kernel length and noise")
        self.length2 = length_A**2
        self.x=np.array([self.features(x)[0] for x in geometries])
        y=np.asarray(energies,dtype=float)
        if y.shape!=(len(geometries),) or not np.isfinite(y).all():
            raise ValueError("Invalid training energies")
        self.mean=y.mean()
        self.amp=max(np.var(y),1e-12)
        matrix=np.array([self.kernel(row) for row in self.x])
        self.chol=np.linalg.cholesky(matrix+noise_Ha**2*np.eye(len(y)))
        self.weights=np.linalg.solve(self.chol.T,np.linalg.solve(self.chol,y-self.mean))

    def features(self,geometry):
        x=np.asarray(geometry,dtype=float)
        if x.shape!=(len(self.elements),3) or not np.isfinite(x).all():
            raise ValueError("Unsupported geometry")
        delta=x[self.i]-x[self.j]
        r=np.linalg.norm(delta,axis=1)
        if min(r)<.1:
            raise ValueError("Coincident atoms")
        return r,delta/r[:,None]

    def kernel(self,r):
        return self.amp*np.exp(-.5*np.sum((r-self.x)**2,axis=1)/self.length2)

    def evaluate(self,geometry,max_sigma_Ha):
        if not np.isfinite(max_sigma_Ha) or max_sigma_Ha<=0:
            raise ValueError("Positive uncertainty threshold required")
        r,unit=self.features(geometry)
        k=self.kernel(r)
        v=np.linalg.solve(self.chol,k)
        sigma=float(np.sqrt(max(0,self.amp-v@v)))
        safe=sigma<=max_sigma_Ha
        result=dict(sigma_Ha=sigma,accepted=safe,request_ab_initio=not safe)
        if not safe:
            return result
        energy=float(self.mean+k@self.weights)
        f=(k*self.weights)@(r-self.x)/self.length2
        forces=np.zeros((len(self.elements),3))
        np.add.at(forces,self.i,f[:,None]*unit)
        np.add.at(forces,self.j,-f[:,None]*unit)
        result.update(energy_Ha=energy,forces_Ha_per_A=forces.tolist())
        return result


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("input",type=Path)
    data=json.loads(cli.parse_args().input.read_text(encoding="utf-8"))
    model=Potential(**data["training"])
    print(json.dumps(dict(format="aether.gp-potential.v1",elements=model.elements,
                     predictions=[model.evaluate(g,data["max_sigma_Ha"]) for g in data["queries"]]),allow_nan=False))


if __name__=="__main__":
    main()
