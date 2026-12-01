"""Molécula, integrales y Hamiltoniano en qubits (Jordan-Wigner), con las convenciones del repo de los workshops:
qubits 0..norb-1 para electrones alfa (↑) y norb..2norb-1 para electrones beta (↓), orden little-endian."""
import numpy as np
from pyscf import gto, scf, cc, mcscf, ao2mo
from qiskit.quantum_info import SparsePauliOp


def fijar_signo_orbitales(C):
    """Hace positivo el primer coeficiente no nulo de cada orbital (PySCF elige el signo al azar)."""
    C = C.copy()
    for j in range(C.shape[1]):
        i = np.flatnonzero(np.abs(C[:, j]) > 1e-6)[0]
        if C[i, j] < 0:
            C[:, j] *= -1
    return C


def cadena_h4(d):
    return [("H", (0.0, 0.0, i * d)) for i in range(4)]


def molecula(atomos, base="sto-3g", n_congelados=0, carga=0):
    """Como en el repo, con carga y con el signo de los orbitales fijo. Agrega CCSD para comparar."""
    mol = gto.M(atom=atomos, basis=base, charge=carga, verbose=0)
    hf = scf.RHF(mol).run()
    hf.mo_coeff = fijar_signo_orbitales(hf.mo_coeff)
    norb = mol.nao_nr() - n_congelados
    n_electrones = mol.nelectron - 2 * n_congelados
    activo = mcscf.CASCI(hf, norb, n_electrones)
    h, constante = activo.get_h1cas()
    g = ao2mo.restore(1, activo.get_h2cas(), norb)
    ccsd = cc.CCSD(hf)
    ccsd.max_cycle = 500
    ccsd.run()
    return {"hf": hf, "norb": norb, "nelec": (n_electrones // 2, n_electrones // 2),
            "h": h, "g": g, "constante": constante, "e_hf": hf.e_tot,
            "e_fci": activo.kernel()[0], "e_ccsd": ccsd.e_tot}


def destruccion_jordan_wigner(p, n_qubits):
    return SparsePauliOp.from_sparse_list(
        [("Z" * p + "X", list(range(p + 1)), 0.5),
         ("Z" * p + "Y", list(range(p + 1)), 0.5j)], n_qubits)


def hamiltoniano_qubits(m, destruccion=destruccion_jordan_wigner):
    """Igual que en el repo: qubits 0..norb-1 alfa, norb..2norb-1 beta."""
    norb = m["norb"]; n_qubits = 2 * norb; h, g = m["h"], m["g"]
    a = [destruccion(p, n_qubits) for p in range(n_qubits)]
    a_dag = [op.adjoint() for op in a]
    salto = [[[a_dag[s * norb + p].dot(a[s * norb + q]).simplify()
               for q in range(norb)] for p in range(norb)] for s in range(2)]
    terminos = [SparsePauliOp("I" * n_qubits, m["constante"])]
    for s in range(2):
        for p in range(norb):
            for q in range(norb):
                terminos.append(h[p, q] * salto[s][p][q])
    for s in range(2):
        for t in range(2):
            for p in range(norb):
                for q in range(norb):
                    segundo = SparsePauliOp.sum([g[p, q, r, u] * salto[t][r][u]
                                                 for r in range(norb) for u in range(norb)])
                    terminos.append(0.5 * salto[s][p][q].dot(segundo))
                    if s == t:
                        for u in range(norb):
                            terminos.append(-0.5 * g[p, q, q, u] * salto[s][p][u])
    return SparsePauliOp.sum(terminos).simplify(atol=1e-10)
