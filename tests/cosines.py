"""Gemmi geometries for 3I4,2F8,I4,6F8.5 direction cosines in nonorthogonal axes."""
import gemmi,numpy as np,tempfile,json,subprocess,sys
from pathlib import Path
exe=Path(sys.argv[1]).resolve()
rng=np.random.default_rng(30048)
A=np.array(gemmi.UnitCell(14,12,10,75,106,99).orth.mat)
norm=lambda x:x/np.linalg.norm(x,axis=-1,keepdims=True)
B=np.linalg.inv(A.T)
h=rng.integers(-7,8,(31,3))
h=h[(h!=0).any(axis=1)]
q=h@B.T;w=.71073
middle=norm(np.cross(q,rng.normal(size=q.shape)))*np.sqrt(1-np.linalg.norm(q*w/2,axis=1,keepdims=True)**2)
i=middle-q*w/2;o=middle+q*w/2
raw=np.stack([-i@norm(B.T).T,o@norm(B.T).T],axis=-1).reshape(-1,6)
def arg(x):return ','.join(map(str,x.ravel()))
with tempfile.TemporaryDirectory() as root:
    d=Path(root)
    f=d/'rays.hkl'
    f.write_text(''.join(''.join(f'{k:4}'for k in v)+f'{t-.3:8.2f}{1:8.2f}{t+1:4}'+''.join(f'{val:8.5f}'for val in r)+'\n' for t,(v,r)in enumerate(zip(h,raw))))
    for H in [np.array([[0,0,1],[1,0,1],[0,1,0]]),np.diag([1,-1,1])]:
        D=A@H.T
        alpha,beta,gamma=[np.degrees(np.arccos(norm(D.T)[j]@norm(D.T)[k]))for j,k in [(1,2),(0,2),(0,1)]]
        C=np.array(gemmi.UnitCell(*np.linalg.norm(D,axis=0),alpha,beta,gamma).orth.mat)
        Q=C@np.linalg.inv(D)
        for key in ('cartesian','direct','reciprocal'):
            out=d/f'{key}.hkl'
            args=[exe,'xprep',f,'--cell','14,12,10,75,106,99','--reindex',arg(H),'--cosines','reciprocal','--export-cosines',key+',vectors,incident','-o',out,'--d-min','1.35']
            process=subprocess.run(args,capture_output=True)
            assert process.returncode==0,process.stderr[:300]
            lines=out.read_text().splitlines()
            assert all(len(line)==80 for line in lines)
            samples=np.array([[float(line[32+8*j:40+8*j]) for j in range(6)]for line in lines[:-1]])
            index=np.array([int(line[28:32])-1 for line in lines[:-1]])
            np.testing.assert_array_equal(index,np.where(1/np.linalg.norm(q,axis=1)>=1.35)[0])
            new_h=np.array([[int(line[4*j:4*j+4]) for j in range(3)]for line in lines[:-1]])
            np.testing.assert_array_equal(new_h,h[index]@H.T)
            T={'direct':C,'reciprocal':np.linalg.inv(C.T),'cartesian':np.eye(3)}[key]
            transform=np.linalg.inv(norm(T.T)).T
            first=samples[:,:3]@transform;second=samples[:,3:]@transform
            np.testing.assert_allclose(first,i[index]@Q.T,atol=2e-5)
            np.testing.assert_allclose(second,o[index]@Q.T,atol=2e-5)
            np.testing.assert_allclose(second-first,w*new_h@np.linalg.inv(C),atol=3e-5)
            print('det',round(np.linalg.det(H)),key,'max Bragg residual',np.abs(second-first-w*new_h@np.linalg.inv(C)).max())
            out.unlink()
