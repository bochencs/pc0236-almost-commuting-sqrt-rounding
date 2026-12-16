import os

if not __debug__:
    raise RuntimeError('Run with assertions enabled')

for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[key] = '3'

from itertools import combinations
import subprocess
import tempfile
import cvxpy as cp
import clarabel
import numpy as np
import scipy
from scipy.linalg import eigh, eigvalsh
import sympy as sp
from mpmath import iv

iv.dps = 65
print('Intervals (65 decimal working digits)')
for label, value in [('sqrt3', iv.sqrt(3)), ('2sqrt3', 2*iv.sqrt(3)),
                     ('4sqrt3', 4*iv.sqrt(3)), ('obstruction', iv.sqrt(2)-1),
                     ('half', iv.mpf(1)/2), ('third', iv.mpf(1)/3),
                     ('sixth', iv.mpf(1)/6), ('quarter', iv.mpf(1)/4),
                     ('lower prefactor',1-1/iv.sqrt(2)), ('Bell trace distance',iv.mpf(3)/4),
                     ('Lieb',iv.mpf(1)/9), ('ABN factor',iv.mpf(1)/400)]:
    print(label, value)
parameter = sp.Symbol('t', real=True)
determinant = (4-4*parameter+4*parameter**2)*(2+2*parameter+4*parameter**2)-8
assert sp.expand(determinant-parameter**2*(16*(parameter-sp.Rational(1,4))**2+15)) == 0
print('symbolic determinant:', sp.factor(determinant))
print('Floating diagnostics only:', np.__version__, scipy.__version__, cp.__version__, clarabel.__version__)
rng = np.random.default_rng(236)
identity = np.eye(2)
pauli = np.array([[[0,1],[1,0]], [[0,-1j],[1j,0]], [[1,0],[0,-1]]])
xx, yy, zz = pauli


compiler = os.environ.get('CXX', 'clang++')
with tempfile.TemporaryDirectory() as work:
    executable = os.path.join(work, 'blocks')
    source = '''
    #include <cmath>
    int main() {
        for (int index=-100000; index<=100000; ++index) {
            long double field=index/100000.L;
            long double first=4-4*field+4*field*field;
            long double second=2+2*field+4*field*field;
            if (first*second < 8 || 6-6*field+4*field*field <= 0) return 1;
        }
    }
    '''
    subprocess.run([compiler,'-O3','-x','c++','-','-o',executable],
                   input=source,text=True,check=True,env=dict(os.environ,TMPDIR=os.path.abspath(work)))
    subprocess.run([executable],check=True)
print(os.path.basename(compiler), '-O3: 200001 block checks passed')


def embed(matrix, sites, count):
    order = list(sites) + [pos for pos in range(count) if pos not in sites]
    axes = np.argsort(order)
    full = np.kron(matrix, np.eye(2**(count-len(sites))))
    return full.reshape([2]*2*count).transpose(*axes, *(axes+count)).reshape(full.shape)


def marginal(vector, sites, count):
    order = list(sites) + [pos for pos in range(count) if pos not in sites]
    flat = vector.reshape([2]*count).transpose(order).reshape(2**len(sites), -1)
    return flat @ flat.conj().T


def norm(matrix):
    return np.linalg.norm(matrix, 2)


def random_psd(size):
    raw = rng.normal(size=(size,size)) + 1j*rng.normal(size=(size,size))
    return raw.conj().T @ raw / norm(raw)**2


def compression(matrix, index, width):
    order = [index] + [pos for pos in range(width) if pos != index]
    blocks = matrix.reshape([2]*2*width).transpose(*order, *(np.array(order)+width)).reshape(2,2**(width-1),2,-1)
    coeff = np.einsum('pji,iajb->pab', pauli, blocks)/2
    best = np.zeros(3)
    for direction in np.eye(3):
        for iteration in range(12):
            values, vectors = eigh(np.einsum('p,pab->ab', direction, coeff))
            state = vectors[:,np.argmax(abs(values))]
            point = np.real(np.einsum('a,pab,b->p', state.conj(), coeff, state))
            length = np.linalg.norm(point)
            if length < 1e-14:
                break
            direction = point/length
            if length > np.linalg.norm(best):
                best = point
    return np.linalg.norm(best), best


def check(name, terms, groups=None, solve=False):
    count = 1+max(max(edge) for edge, matrix in terms)
    if groups is None:
        groups = list(range(len(terms)))
    full = [embed(matrix, edge, count) for edge, matrix in terms]
    pairs = [(left,right) for left,right in combinations(range(len(terms)),2) if groups[left]!=groups[right]]
    delta = 0.
    for left,right in pairs:
        edge, first = terms[left]
        other, second = terms[right]
        assert len(set(edge)&set(other)) <= 1
        if set(edge)&set(other):
            union = sorted(set(edge+other))
            first, second = [embed(matrix,[union.index(site) for site in support],len(union))
                             for support,matrix in (terms[left], terms[right])]
            delta = max(delta,norm(first@second-second@first))
    rounded = [matrix.copy() for edge,matrix in terms]
    max_step = 0.
    choices = []
    for site in range(count):
        strongest = {}
        for idx,(edge,matrix) in enumerate(terms):
            if site in edge:
                strength, point = compression(matrix, edge.index(site), len(edge))
                group = groups[idx]
                if group not in strongest or strength > strongest[group][0]:
                    strongest[group] = strength,point
        ranked = sorted(strongest,key=lambda group: -strongest[group][0])
        if len(ranked)<2:
            continue
        strength, point = strongest[ranked[1]]
        weak = strength <= np.sqrt(delta/3)+1e-13
        choices.append('E' if weak else 'D')
        for idx,(edge,matrix) in enumerate(terms):
            if site not in edge or (weak and groups[idx]==ranked[0]):
                continue
            axes = pauli if weak else [np.einsum('p,pab->ab',point/strength,pauli)]
            def channel(arg):
                total = arg.copy()
                for axis in axes:
                    unitary = embed(axis,[edge.index(site)],len(edge))
                    total = total + unitary@arg@unitary
                return total/(len(axes)+1)
            max_step = max(max_step,norm(channel(matrix)-matrix))
            rounded[idx] = channel(rounded[idx])
    assert max_step <= np.sqrt(3*delta)+1e-10
    approx = [embed(matrix,edge,count) for (edge,original),matrix in zip(terms,rounded)]
    for left,right in pairs:
        assert norm(approx[left]@approx[right]-approx[right]@approx[left]) < 1e-10
    original = sum(full)/len(terms)
    error = norm(original-sum(approx)/len(terms))
    assert error <= np.mean([len(edge) for edge,matrix in terms])*np.sqrt(3*delta)+1e-10
    energy, states = eigh(original,subset_by_index=[0,0])
    print(name, ''.join(choices), 'delta %.8g step %.8g error %.8g E0 %.8g' % (delta,max_step,error,energy[0]))
    if solve:
        density = cp.Variable(original.shape, hermitian=True)
        problem = cp.Problem(cp.Minimize(cp.real(cp.trace(original@density))), [density >> 0,cp.trace(density)==1])
        value = problem.solve(solver='CLARABEL',max_threads=3)
        assert abs(value-energy[0])<2e-7
        print('  SDP',problem.status,'abs discrepancy %.3g'%abs(value-energy[0]))
    if all(len(edge)==2 for edge,matrix in terms):
        test_product(states[:,0],count,terms)


def test_product(vector,count,terms):
    singles = [marginal(vector,[site],count) for site in range(count)]
    occupied = set()
    losses = []
    for edge,matrix in terms:
        left,right = edge
        pair = marginal(vector,edge,count)
        replacement = np.kron(singles[left],singles[right])
        if sum(abs(eigvalsh(pair-replacement))) > 1+1e-10:
            assert not occupied.intersection(edge)
            occupied.update(edge)
            basis = eigh(singles[left])[1]
            unitary = np.kron(basis@zz@basis.conj().T,identity)
            replacement = (pair+unitary@pair@unitary)/2
        assert sum(abs(eigvalsh(pair-replacement))) <= 1+1e-9
        losses.append(np.trace(matrix@(replacement-pair)).real)
    assert max(losses)<=.5+1e-9
    return max(losses)


spin = sum(np.kron(axis,axis) for axis in pauli)
singlet = (np.eye(4)-spin)/4
for amount in [1.,.01,.0001]:
    first = embed(np.kron(xx,xx),[0,1],3)*amount/2
    second = embed(np.kron(zz,zz),[1,2],3)*amount/2
    comm = norm(first@second-second@first)
    radius = (np.sqrt(2)-1)*amount/2
    assert np.isclose(comm,amount**2/2,atol=1e-18)
    assert abs(2*radius*amount+2*radius**2-comm)<1e-14
    check('obstruction '+str(amount), [((0,1),(np.eye(4)+amount*np.kron(xx,xx))/2),
                                      ((1,2),(np.eye(4)+amount*np.kron(zz,zz))/2)],solve=amount==1)
check('triangle', [(edge,np.eye(4)-singlet) for edge in combinations(range(3),2)],solve=True)
check('Bell', [((0,1),np.eye(4)-singlet)],solve=True)
assert abs(test_product(eigh(singlet)[1][:,-1],2,[((0,1),np.eye(4)-singlet)])-.5)<1e-12
check('cluster', [((0,1,2),random_psd(8)),((1,2),random_psd(4)),((2,3),random_psd(4))],[0,0,1])
for trial in range(6):
    for width in (2,3):
        edges = [(0,1),(1,2),(2,3),(0,3)] if width==2 else [(0,1,2),(2,3,4),(0,4,5)]
        check('random'+str(width),[(edge,random_psd(2**width)) for edge in edges],solve=trial==0 and width==2)
        if width==3 and trial==0:
            check('short3',[(edges[0],random_psd(8)),((2,3),random_psd(4))],solve=True)
for tilt in (0.,1e-6,.01,.5):
    check('tilt '+str(tilt), [((0,site),(np.eye(4)+np.kron(np.cos(site*tilt)*zz+np.sin(site*tilt)*xx,xx))/2)
                              for site in range(1,5)])
worst = -1
for trial in range(500):
    vector = rng.normal(size=8)+1j*rng.normal(size=8)
    worst = max(worst,test_product(vector/np.linalg.norm(vector),3,[(edge,random_psd(4)) for edge in combinations(range(3),2)]))
print('500 Haar triples maximum observed loss', worst)
for value in np.linspace(-1,1,401):
    witness = 4*np.eye(8)+embed(spin,[0,1],3)+embed(spin,[0,2],3)+4*value**2*np.eye(8)
    witness -= value*(4*embed(zz,[0],3)+embed(zz,[1],3)+embed(zz,[2],3))
    assert eigvalsh(witness)[0]>=-1e-12
print('401 covariance witnesses PSD')
for length in (2,3,4):
    cyclic = (np.eye(length,dtype=int)+np.roll(np.eye(length,dtype=int),1,axis=1))%2
    for kind,base in [('toric',cyclic),('open HGP',cyclic[:-1])]:
        rows,cols = base.shape
        checks_x = np.hstack((np.kron(base,np.eye(cols,dtype=int)),np.kron(np.eye(rows,dtype=int),base.T)))
        checks_z = np.hstack((np.kron(np.eye(cols,dtype=int),base),np.kron(base.T,np.eye(rows,dtype=int))))
        overlaps = checks_x@checks_z.T
        assert not np.any(overlaps%2) and overlaps.max()==2
        print(kind,length,'qubits',checks_x.shape[1],'double overlaps',np.sum(overlaps==2),'outside singleton hypothesis')
print('PASS')
