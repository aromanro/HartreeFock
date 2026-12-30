"""Small independent PT2 targets. Run with NumPy, SciPy and PySCF. No C++ dependencies."""
from itertools import combinations, product
from collections import defaultdict
import numpy as np
from pyscf import gto, scf, mcscf, fci, mrpt, ao2mo, lib

if not __debug__:
    raise RuntimeError("Run without -O so reference checks are enabled.")

lib.num_threads(2)

def parent(geometry, k=2, optimize=False, ne=2):
    mol = gto.M(atom=geometry, basis="sto-3g", unit="Bohr",
                cart=True, symmetry=False, verbose=0)
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-13
    mf.kernel()
    assert mf.converged
    mc = (mcscf.CASSCF if optimize else mcscf.CASCI)(mf, k, ne)
    mc.fcisolver = fci.direct_spin0.FCISolver(mol)
    mc.fcisolver.conv_tol = 1e-14
    if optimize:
        mc.conv_tol = 1e-12
        mc.conv_tol_grad = 1e-7
        mc.max_cycle_macro = 150
    mc.kernel()
    assert mc.converged
    return mf, mc

def reference(mc):
    pt = mrpt.NEVPT(mc, root=0)
    pt.verbose = 4
    correction = pt.kernel()
    print("CAS, correction, total", mc.e_tot, correction, mc.e_tot + correction)
    return correction

lih = "Li 0 0 0; H 0 0 3"
h4 = "H 0 0 0; H 1.6 .2 -.3; H -.4 2 .7; H .6 .4 1.8"
h6 = "; ".join(f"H 0 0 {1.8*i}" for i in range(6))
cases = [("H 0 0 0; H 0 0 1.4", 1, False), (lih, 2, False),
         (lih, 2, True), (h4, 2, True), (h6, 2, False),
         (h6, 2, True), (h6, 4, False, 4)]

def tiny(mf, mc):
    mol, C, nc, k = mf.mol, mc.mo_coeff, mc.ncore, mc.ncas
    m = C.shape[1]
    assert m <= 6 and mol.spin == 0
    core, act, virt = range(nc), range(nc, nc+k), range(nc+k, m)
    h = C.T @ mf.get_hcore() @ C
    v = ao2mo.kernel(mol, C, compact=False).reshape((m,)*4)
    d = np.zeros((m, m))
    d[:nc, :nc] = 2*np.eye(nc)
    d[np.ix_(act, act)] = mc.fcisolver.make_rdm1(mc.ci, k, mc.nelecas)
    f = (h + np.einsum("rs,pqrs->pq", d, v)
           - .5*np.einsum("rs,prqs->pq", d, v))
    for block in (core, virt):
        z = f[np.ix_(block, block)]
        assert np.linalg.norm(z - np.diag(z.diagonal())) < 1e-7

    strings = list(combinations(range(m), mol.nelectron//2))
    basis = [a + tuple(m+i for i in b) for b in strings for a in strings]
    index = {x:i for i, x in enumerate(basis)}
    D = len(basis)
    O = np.zeros((m, m, D, D))
    groups = defaultdict(list)
    for i, occ in enumerate(basis):
        holes = tuple(j for j in core for z in (j, j+m) if z not in occ)
        parts = tuple(j for j in virt for z in (j, j+m) if z in occ)
        groups[holes, parts].append(i)
        for t, y in enumerate(occ):
            for p in range(m):
                r = p + m*(y//m)
                tmp = list(occ)
                tmp.pop(t)
                if r in tmp:
                    continue
                tmp.append(r)
                tmp.sort()
                O[p, y%m, index[tuple(tmp)], i] += (-1)**(t+tmp.index(r))

    def operator(one, two):
        h1 = one - .5*np.einsum("pqqs->ps", two)
        X = O.reshape(m*m, D, D)
        Y = (two.reshape(m*m, -1) @ X.reshape(m*m, -1)).reshape(X.shape)
        return np.einsum("pq,pqij->ij", h1, O) + .5*(X @ Y).sum(axis=0)

    H = operator(h, v) + mol.energy_nuc()*np.eye(D)
    cas = groups[(), ()]
    vals, U = np.linalg.eigh(H[np.ix_(cas, cas)])
    assert abs(vals[0] - mc.e_tot) < 1e-9
    psi = np.zeros(D)
    psi[cas] = U[:, 0]
    src = H @ psi
    src[cas] = 0.

    hA, vA = np.zeros_like(h), np.zeros_like(v)
    for i, j in product(act, repeat=2):
        hA[i, j] = h[i, j] + sum(2*v[i,j,z,z]-v[i,z,z,j] for z in core)
    block = np.ix_(act, act, act, act)
    vA[block] = v[block]
    HA = operator(hA, vA)
    EA = psi @ HA @ psi
    by_class = defaultdict(float)
    for (holes, parts), rows in groups.items():
        w = src[rows]
        norm = w @ w
        if norm < 1e-14:
            continue
        off = sum(f[a,a] for a in parts) - sum(f[i,i] for i in holes)
        gap = off + (w @ HA[np.ix_(rows, rows)] @ w)/norm - EA
        assert gap > 0
        by_class[len(holes), len(parts)] -= norm/gap

    F = np.einsum("pq,pqij->ij", f, O)
    F0 = F - (psi @ F @ psi)*np.eye(D)
    exc = list(product(range(nc, m), range(nc+k)))
    cols = []
    for p, q in exc:
        x = O[p, q] @ psi
        if p in virt or q in core:
            cols.append(x)
        for r, s in exc:
            if p in virt or r in virt or q in core or s in core:
                cols.append(O[r, s] @ x)
    B = np.array(cols).T
    X, singular, _ = np.linalg.svd(B, full_matrices=False)
    X = X[:, singular > 1e-9]
    b = X.T @ src
    assert np.linalg.norm(src - X @ b) < 1e-9
    A = X.T @ F0 @ X
    assert np.min(np.abs(np.linalg.eigvalsh(A))) > 1e-8
    t = np.linalg.solve(A, -b)
    assert np.linalg.norm(A @ t + b) < 1e-10
    print("SC classes", dict(sorted(by_class.items())))
    print("columns, rank, Fock correction", B.shape[1], len(b), b @ t)
    return sum(by_class.values()), b @ t


def linked_system(mf, mc):
    """Return the shifted Fock operator, orthonormal span and source in FCI order."""
    from scipy.sparse import coo_matrix, eye, kron
    mol, C, nc, k = mf.mol, mc.mo_coeff, mc.ncore, mc.ncas
    m, ne = C.shape[1], mol.nelectron // 2
    strings = fci.cistring.make_strings(range(m), ne)
    n = len(strings)
    act = fci.cistring.make_strings(range(k), ne - nc)
    ids = np.searchsorted(strings, (act << nc) + (1 << nc) - 1)
    psi = np.zeros((n, n))
    psi[np.ix_(ids, ids)] = mc.ci
    h = C.T @ mf.get_hcore() @ C
    v = ao2mo.kernel(mol, C)
    h2 = fci.direct_spin1.absorb_h1e(h, v, m, 2*ne, .5)
    src = fci.direct_spin1.contract_2e(h2, psi, m, 2*ne)
    assert abs(np.sum(src*psi) + mol.energy_nuc() - mc.e_tot) < 1e-9
    src[np.ix_(ids, ids)] = 0.
    links = fci.cistring.gen_linkstr_index(range(m), ne)
    a, i, dest, sign = links.reshape(-1,4).T
    orig = np.arange(n).repeat(links.shape[1])

    def E(p, q):
        mask = (a == p) & (i == q)
        e = coo_matrix((sign[mask], (dest[mask], orig[mask])), shape=(n,n))
        return kron(e, eye(n), format="csr") + kron(eye(n), e, format="csr")

    f = C.T @ mc.get_fock() @ C
    F = sum(f[p,q] * E(p,q) for p,q in product(range(m), repeat=2))
    F -= (psi.ravel() @ F @ psi.ravel()) * eye(n*n)
    exc = {(p,q): E(p,q) for p,q in product(range(nc,m), range(nc+k))}
    columns = []
    for (p,q), op in exc.items():
        w = op @ psi.ravel()
        if p >= nc+k or q < nc:
            columns.append(w)
        for (r,s), other in exc.items():
            if max(p,r) >= nc+k or min(q,s) < nc:
                columns.append(other @ w)
    U, sigma, _ = np.linalg.svd(np.array(columns).T, full_matrices=False)
    U = U[:, sigma > 1e-9]
    src = src.ravel()
    assert np.linalg.norm(src - U @ (U.T @ src)) < 1e-9
    return F.tocsr(), U, src, strings


def linked_fock(mf, mc):
    """Larger check via PySCF FCI Hamiltonian products and sparse spin-string links."""
    F, U, src, _ = linked_system(mf, mc)
    b = U.T @ src
    t = np.linalg.solve(U.T @ (F @ U), -b)
    print("linked Fock rank, correction", len(t), b @ t)
    return b @ t


# Reference values in caspt2_nevpt2_details.md, sections 8.3 and 8.4.
targets = [
    (-1.116714325063, -.010359155964, -.013157870053),
    (-7.862504477546, -.010180474714, -.012727779980),
    (-7.881214343110, -.000749390695, -.001096968627),
    (-1.878322934750, -.015824114573, -.017863884477),
    (-3.170228733082, -.055938566802, -.052658065242),
    (-3.176655781962, -.037865315354, -.043900239664),
    (-3.205043792969, -.032072830358, -.029683641006),
]
if __name__ == "__main__":
    for case, target in zip(cases, targets):
        mf, mc = parent(*case)
        sc, ss = tiny(mf, mc)
        assert abs(sc - reference(mc)) < 1e-8
        np.testing.assert_allclose([mc.e_tot, sc, ss], target, atol=1e-7, rtol=0.)
    # Cross-check fixed-orbital cases with two inactive pairs via a
    # second operator construction, using PySCF links instead of hand-built E.
    for n, k, correction in [(6, 2, -.052658065242), (8, 4, -.056290934735)]:
        mf, mc = parent("; ".join(f"H 0 0 {1.8*i}" for i in range(n)), k, False, k)
        assert abs(linked_fock(mf, mc) - correction) < 1e-8
        if n == 8:
            assert abs(reference(mc) + .059559205923) < 1e-8
    # M_S = 1 on the same closed-shell orbitals used for M_S = 0 in C++.
    mf, _ = parent(h4)
    triplet = mcscf.CASCI(mf, 2, (2, 0))
    triplet.fcisolver.spin = 2
    triplet.kernel()
    assert abs(triplet.e_tot + 1.781847034709) < 1e-7
    assert abs(reference(triplet) + .027944865618) < 1e-7
    opt = mcscf.CASSCF(mf, 2, (2, 0))
    opt.fcisolver.spin = 2
    opt.conv_tol = 1e-12
    opt.conv_tol_grad = 1e-7
    opt.kernel()
    assert opt.converged and abs(reference(opt) + .016778507472) < 1e-7
    for orbitals, value in [(mf.mo_coeff, -.033674453458), (opt.mo_coeff, -.018012759800)]:
        ci = mcscf.CASCI(mf, 2, (1, 1))
        ci.canonicalization = False
        ci.fcisolver.nroots = 4
        ci.kernel(orbitals)
        for energy, vec in zip(ci.e_tot, ci.ci):
            if abs(ci.fcisolver.spin_square(vec, 2, 2)[0] - 2.) < 1e-8:
                ci.e_tot, ci.ci = energy, vec
                ci.fcisolver.nroots = 1
                assert abs(linked_fock(mf, ci) - value) < 1e-7
                break
        else:
            raise AssertionError("Missing H4 triplet")
