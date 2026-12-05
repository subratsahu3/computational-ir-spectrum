import {
  DFT_METHODS,
  DFT_MOLECULES,
  evaluatePotentialEnergyEv,
  type AtomSpec,
  type DftMethodId,
  type DftMoleculeId,
} from './dftGeometry';
import { cyclicJacobiEigen, linspace, lorentzian } from './mathUtils';

export interface NormalMode {
  modeIndex: number;
  unscaledCm1: number;
  scaledCm1: number;
  irIntensityKmMol: number;
  symmetryGuess: string;
  referenceCm1: number | null;
  displacementVectors: [number, number, number][]; // per atom
}

export interface CompIrResult {
  atoms: AtomSpec[];
  modes: NormalMode[];
  wavenumbers: number[]; // 4000..400 cm^-1
  predictedAbsorbance: number[];
  referenceAbsorbance: number[];
  maeCm1: number;
  rmseCm1: number;
}

const EXP_IR_REFERENCES: Record<DftMoleculeId, { freq: number; intensity: number; label: string }[]> = {
  h2o: [
    { freq: 1595, intensity: 72, label: 'H-O-H bend (A1)' },
    { freq: 3657, intensity: 18, label: 'Sym O-H stretch (A1)' },
    { freq: 3756, intensity: 48, label: 'Asym O-H stretch (B2)' },
  ],
  nh3: [
    { freq: 950, intensity: 115, label: 'Umbrella inversion (A1)' },
    { freq: 1627, intensity: 38, label: 'Asym bend (E)' },
    { freq: 3337, intensity: 22, label: 'Sym N-H stretch (A1)' },
    { freq: 3444, intensity: 28, label: 'Asym N-H stretch (E)' },
  ],
  ch4: [
    { freq: 1306, intensity: 45, label: 'Triply degen bend (T2)' },
    { freq: 3019, intensity: 75, label: 'Triply degen C-H stretch (T2)' },
  ],
  co2: [
    { freq: 667, intensity: 85, label: 'O=C=O bend (Pi_u)' },
    { freq: 2349, intensity: 260, label: 'Asym C=O stretch (Sigma_u+)' },
  ],
  ch2o: [
    { freq: 1167, intensity: 12, label: 'CH2 wag (B1)' },
    { freq: 1249, intensity: 22, label: 'CH2 rock (B2)' },
    { freq: 1500, intensity: 28, label: 'CH2 scissor (A1)' },
    { freq: 1746, intensity: 125, label: 'C=O stretch (A1)' },
    { freq: 2782, intensity: 68, label: 'Sym C-H stretch (A1)' },
    { freq: 2843, intensity: 74, label: 'Asym C-H stretch (B2)' },
  ],
  c2h4: [
    { freq: 826, intensity: 14, label: 'CH2 rock' },
    { freq: 949, intensity: 95, label: 'CH2 wag (B1u)' },
    { freq: 1444, intensity: 24, label: 'CH2 scissor (B2u)' },
    { freq: 2989, intensity: 26, label: 'Sym C-H stretch (B3u)' },
    { freq: 3106, intensity: 34, label: 'Asym C-H stretch (B2u)' },
  ],
  ch3oh: [
    { freq: 1033, intensity: 110, label: 'C-O stretch' },
    { freq: 1345, intensity: 35, label: 'O-H in-plane bend' },
    { freq: 1455, intensity: 28, label: 'CH3 bend' },
    { freq: 2844, intensity: 52, label: 'Sym CH3 stretch' },
    { freq: 2980, intensity: 64, label: 'Asym CH3 stretch' },
    { freq: 3681, intensity: 45, label: 'Free O-H stretch' },
  ],
  c6h6: [
    { freq: 673, intensity: 105, label: 'Out-of-plane C-H bend (A2u)' },
    { freq: 1038, intensity: 22, label: 'In-plane C-H bend (E1u)' },
    { freq: 1486, intensity: 35, label: 'Ring C=C stretch (E1u)' },
    { freq: 3064, intensity: 58, label: 'Aromatic C-H stretch (E1u)' },
  ],
};

/** Compute mass-weighted Cartesian Hessian via central finite differences and diagonalize */
export function computeComputationalIr(
  molId: DftMoleculeId,
  methodId: DftMethodId,
  fwhmCm1 = 22
): CompIrResult {
  const mol = DFT_MOLECULES[molId];
  const method = DFT_METHODS[methodId];
  // Use exact reference coordinates scaled by method bondScaleFactor for equilibrium Hessian
  const atoms: AtomSpec[] = mol.atoms.map((a) => ({
    ...a,
    x: a.x * method.bondScaleFactor,
    y: a.y * method.bondScaleFactor,
    z: a.z * method.bondScaleFactor,
  }));

  const nAtoms = atoms.length;
  const dof = nAtoms * 3;
  const H: number[][] = Array.from({ length: dof }, () => new Array(dof).fill(0));
  const h = 2e-3; // Angstrom step
  const keys: ('x' | 'y' | 'z')[] = ['x', 'y', 'z'];

  const evalEnergy = (arr: AtomSpec[]) => evaluatePotentialEnergyEv(arr, mol, method);

  const e0 = evalEnergy(atoms);
  const work = atoms.map((a) => ({ ...a }));

  for (let i = 0; i < dof; i++) {
    const ai = Math.floor(i / 3);
    const ki = keys[i % 3];
    const origI = work[ai][ki];

    work[ai][ki] = origI + h;
    const ep = evalEnergy(work);
    work[ai][ki] = origI - h;
    const em = evalEnergy(work);
    work[ai][ki] = origI;

    H[i][i] = (ep - 2 * e0 + em) / (h * h);

    for (let j = i + 1; j < dof; j++) {
      const aj = Math.floor(j / 3);
      const kj = keys[j % 3];
      const origJ = work[aj][kj];

      work[ai][ki] = origI + h;
      work[aj][kj] = origJ + h;
      const epp = evalEnergy(work);

      work[aj][kj] = origJ - h;
      const epm = evalEnergy(work);

      work[ai][ki] = origI - h;
      work[aj][kj] = origJ + h;
      const emp = evalEnergy(work);

      work[aj][kj] = origJ - h;
      const emm = evalEnergy(work);

      work[ai][ki] = origI;
      work[aj][kj] = origJ;

      const hij = (epp - epm - emp + emm) / (4 * h * h);
      H[i][j] = hij;
      H[j][i] = hij;
    }
  }

  // Mass-weight: H_mw[i][j] = H[i][j] / sqrt(m_i * m_j)
  const Hmw: number[][] = Array.from({ length: dof }, () => new Array(dof).fill(0));
  for (let i = 0; i < dof; i++) {
    const mi = atoms[Math.floor(i / 3)].mass;
    for (let j = 0; j < dof; j++) {
      const mj = atoms[Math.floor(j / 3)].mass;
      Hmw[i][j] = H[i][j] / Math.sqrt(mi * mj);
    }
  }

  const { eigenvalues, eigenvectors } = cyclicJacobiEigen(Hmw, 70, 1e-10);

  // Convert eigenvalue (eV / (amu * A^2)) to wavenumber (cm^-1):
  // 1 eV/(amu*A^2) -> sqrt(e * 1e20 / amu_kg) / (2*pi*c*100) ~ 521.47 cm^-1
  const CONV = 521.47;
  const isLinear = molId === 'co2';
  const expectedVibCount = isLinear ? dof - 5 : dof - 6;

  // Pick top expectedVibCount vibrational modes (ignoring translational/rotational zero modes)
  const positiveIndices = eigenvalues
    .map((ev, idx) => ({ ev, idx }))
    .filter((item) => item.ev > 0.08)
    .slice(-expectedVibCount);

  const refs = EXP_IR_REFERENCES[molId] ?? [];
  const modes: NormalMode[] = positiveIndices.map((item, k) => {
    const unscaled = CONV * Math.sqrt(item.ev);
    const scaled = unscaled * method.irScaleFactor;

    // Mass-unweight eigenvector & normalize
    const disp: [number, number, number][] = [];
    let dmx = 0;
    let dmy = 0;
    let dmz = 0;
    let normSq = 0;
    for (let a = 0; a < nAtoms; a++) {
      const invSqrtM = 1 / Math.sqrt(atoms[a].mass);
      const vx = eigenvectors[a * 3][item.idx] * invSqrtM;
      const vy = eigenvectors[a * 3 + 1][item.idx] * invSqrtM;
      const vz = eigenvectors[a * 3 + 2][item.idx] * invSqrtM;
      normSq += vx * vx + vy * vy + vz * vz;
      disp.push([vx, vy, vz]);
    }
    const norm = Math.sqrt(Math.max(1e-12, normSq));
    for (let a = 0; a < nAtoms; a++) {
      disp[a] = [disp[a][0] / norm, disp[a][1] / norm, disp[a][2] / norm];
      dmx += atoms[a].charge * disp[a][0];
      dmy += atoms[a].charge * disp[a][1];
      dmz += atoms[a].charge * disp[a][2];
    }
    // IR intensity proportional to |dmu/dQ|^2 (km/mol scale)
    const irInt = 420 * (dmx * dmx + dmy * dmy + dmz * dmz);

    // Closest reference band
    let bestRef: { freq: number; label: string } | null = null;
    let bestDist = 350;
    for (const r of refs) {
      const dist = Math.abs(r.freq - scaled);
      if (dist < bestDist) {
        bestDist = dist;
        bestRef = r;
      }
    }

    return {
      modeIndex: k + 1,
      unscaledCm1: unscaled,
      scaledCm1: scaled,
      irIntensityKmMol: irInt,
      symmetryGuess: bestRef ? bestRef.label : `Normal Mode ν${k + 1}`,
      referenceCm1: bestRef ? bestRef.freq : null,
      displacementVectors: disp,
    };
  });

  const wavenumbers = linspace(4000, 400, 721);
  const predictedAbsorbance = wavenumbers.map((wn) => {
    let val = 0;
    for (const m of modes) {
      val += (m.irIntensityKmMol / 150) * lorentzian(wn, m.scaledCm1, fwhmCm1);
    }
    return val;
  });

  const referenceAbsorbance = wavenumbers.map((wn) => {
    let val = 0;
    for (const r of refs) {
      val += (r.intensity / 150) * lorentzian(wn, r.freq, fwhmCm1);
    }
    return val;
  });

  const matched = modes.filter((m) => m.referenceCm1 !== null);
  const mae =
    matched.length > 0
      ? matched.reduce((acc, m) => acc + Math.abs(m.scaledCm1 - (m.referenceCm1 ?? m.scaledCm1)), 0) /
        matched.length
      : 0;
  const rmse =
    matched.length > 0
      ? Math.sqrt(
          matched.reduce((acc, m) => acc + Math.pow(m.scaledCm1 - (m.referenceCm1 ?? m.scaledCm1), 2), 0) /
            matched.length
        )
      : 0;

  return {
    atoms,
    modes,
    wavenumbers,
    predictedAbsorbance,
    referenceAbsorbance,
    maeCm1: mae,
    rmseCm1: rmse,
  };
}
