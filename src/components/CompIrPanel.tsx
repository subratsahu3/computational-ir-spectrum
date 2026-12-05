import { useMemo, useState } from 'react';
import { Activity, Download } from 'lucide-react';
import { computeComputationalIr } from '../chem/compIR';
import { DFT_METHODS, DFT_MOLECULES, type DftMethodId, type DftMoleculeId } from '../chem/dftGeometry';
import { downloadTextFile } from '../utils/ioUtils';
import { MoleculeViewer3D } from './MoleculeViewer3D';
import { ScientificPlot } from './ScientificPlot';

export function CompIrPanel() {
  const [molId, setMolId] = useState<DftMoleculeId>('ch2o');
  const [methodId, setMethodId] = useState<DftMethodId>('b3lyp_631gd');
  const [fwhmCm1, setFwhmCm1] = useState(24);
  const [selectedModeIdx, setSelectedModeIdx] = useState(0);
  const [animateMode, setAnimateMode] = useState(true);

  const ir = useMemo(
    () => computeComputationalIr(molId, methodId, fwhmCm1),
    [molId, methodId, fwhmCm1]
  );

  const activeMode = ir.modes[Math.min(selectedModeIdx, Math.max(0, ir.modes.length - 1))];
  const mol = DFT_MOLECULES[molId];
  const method = DFT_METHODS[methodId];

  return (
    <div className="module-grid">
      <aside className="panel">
        <div className="panel-header">
          <div>
            <h2 className="panel-title">
              <Activity size={17} />
              6. Computational IR Prediction
            </h2>
            <p className="panel-subtitle">Mass-weighted Hessian normal modes &amp; scaling</p>
          </div>
        </div>

        <div className="control-group">
          <div className="control-label"><span>Molecule</span></div>
          <select
            value={molId}
            onChange={(e) => {
              setMolId(e.target.value as DftMoleculeId);
              setSelectedModeIdx(0);
            }}
          >
            {(Object.keys(DFT_MOLECULES) as DftMoleculeId[]).map((id) => (
              <option key={id} value={id}>
                {DFT_MOLECULES[id].name} ({DFT_MOLECULES[id].formula})
              </option>
            ))}
          </select>
        </div>

        <div className="control-group">
          <div className="control-label"><span>Functional / Scaling Factor</span></div>
          <select value={methodId} onChange={(e) => setMethodId(e.target.value as DftMethodId)}>
            {(Object.keys(DFT_METHODS) as DftMethodId[]).map((id) => (
              <option key={id} value={id}>
                {DFT_METHODS[id].label} (×{DFT_METHODS[id].irScaleFactor})
              </option>
            ))}
          </select>
        </div>

        <div className="control-group">
          <div className="control-label">
            <span>Lorentzian Broadening (FWHM)</span>
            <span className="control-value">{fwhmCm1} cm⁻¹</span>
          </div>
          <input
            type="range"
            min={8}
            max={60}
            step={2}
            value={fwhmCm1}
            onChange={(e) => setFwhmCm1(Number(e.target.value))}
          />
        </div>

        <div className="toggle-row">
          <span>Animate Selected Normal Mode in 3D</span>
          <input
            type="checkbox"
            checked={animateMode}
            onChange={(e) => setAnimateMode(e.target.checked)}
          />
        </div>

        <hr className="divider" />
        <p className="panel-subtitle" style={{ marginBottom: '0.75rem' }}>
          Diagonalizes the 3N×3N mass-weighted Cartesian Hessian H<sub>mw</sub> = M<sup>−1/2</sup>HM<sup>−1/2</sup> via cyclic Jacobi and applies anharmonic scale factor λ<sub>scale</sub> = {method.irScaleFactor}.
        </p>

        <button
          type="button"
          className="btn btn-primary"
          onClick={() => {
            const rows = [
              'mode,unscaled_cm1,scaled_cm1,ir_intensity_km_mol,reference_cm1,assignment',
              ...ir.modes.map(
                (m) =>
                  `${m.modeIndex},${m.unscaledCm1.toFixed(1)},${m.scaledCm1.toFixed(1)},${m.irIntensityKmMol.toFixed(1)},${m.referenceCm1 ?? ''},"${m.symmetryGuess}"`
              ),
            ];
            downloadTextFile(`comp_ir_${molId}_${methodId}.csv`, rows.join('\n'));
          }}
        >
          <Download size={14} />
          Export Normal Modes CSV
        </button>
      </aside>

      <div className="canvas-stack">
        <div className="kpi-grid">
          <div className="kpi-card">
            <div className="kpi-label">Vibrational Modes</div>
            <div className="kpi-value">{ir.modes.length}</div>
            <div className="kpi-sub">
              {molId === 'co2' ? '3N − 5 (Linear)' : '3N − 6 (Non-linear)'}
            </div>
          </div>
          <div className="kpi-card">
            <div className="kpi-label">Scaling Factor</div>
            <div className="kpi-value">{method.irScaleFactor.toFixed(4)}</div>
            <div className="kpi-sub">{method.id.toUpperCase()}</div>
          </div>
          <div className="kpi-card">
            <div className="kpi-label">MAE vs Experimental</div>
            <div className="kpi-value" style={{ color: 'var(--accent-emerald)' }}>
              {ir.maeCm1.toFixed(1)} cm⁻¹
            </div>
            <div className="kpi-sub">RMSE: {ir.rmseCm1.toFixed(1)} cm⁻¹</div>
          </div>
          <div className="kpi-card">
            <div className="kpi-label">Selected Mode</div>
            <div className="kpi-value">
              {activeMode ? `${activeMode.scaledCm1.toFixed(0)} cm⁻¹` : '—'}
            </div>
            <div className="kpi-sub">{activeMode?.symmetryGuess ?? ''}</div>
          </div>
        </div>

        <div className="two-col">
          <ScientificPlot
            title={`Predicted vs Reference IR Spectrum (${mol.name})`}
            subtitle="Solid cyan: DFT scaled normal-mode spectrum · Dashed amber: Experimental NIST reference"
            xLabel="Wavenumber (cm⁻¹)"
            yLabel="Normalized IR Intensity"
            series={[
              {
                label: `Predicted (${method.id.toUpperCase()})`,
                x: ir.wavenumbers,
                y: ir.predictedAbsorbance,
                color: '#38bdf8',
                mode: 'area',
              },
              {
                label: 'Reference Experimental',
                x: ir.wavenumbers,
                y: ir.referenceAbsorbance,
                color: '#fbbf24',
                dashed: true,
              },
            ]}
            reverseX
            xMin={400}
            xMax={4000}
            height={300}
            exportFilename={`comp_ir_${molId}.png`}
          />

          <MoleculeViewer3D
            title={`3D Normal Mode Visualization (ν${activeMode?.modeIndex ?? 1})`}
            subtitle={activeMode ? `${activeMode.scaledCm1.toFixed(1)} cm⁻¹ — ${activeMode.symmetryGuess}` : ''}
            atoms={ir.atoms}
            bonds={mol.bonds}
            displacementVectors={activeMode?.displacementVectors}
            animateMode={animateMode}
            height={300}
          />
        </div>

        <div className="panel">
          <div className="panel-header">
            <h3 className="panel-title">Calculated Vibrational Normal Modes (Click row to animate in 3D)</h3>
          </div>
          <div className="data-table-wrap">
            <table className="data-table">
              <thead>
                <tr>
                  <th>Mode</th>
                  <th>Unscaled (cm⁻¹)</th>
                  <th>Scaled (cm⁻¹)</th>
                  <th>IR Intensity (km/mol)</th>
                  <th>Ref Exp (cm⁻¹)</th>
                  <th>Assignment</th>
                </tr>
              </thead>
              <tbody>
                {ir.modes.map((m, idx) => (
                  <tr
                    key={m.modeIndex}
                    className={idx === selectedModeIdx ? 'selected-row' : ''}
                    style={{ cursor: 'pointer' }}
                    onClick={() => setSelectedModeIdx(idx)}
                  >
                    <td>ν{m.modeIndex}</td>
                    <td>{m.unscaledCm1.toFixed(1)}</td>
                    <td style={{ color: 'var(--accent-cyan)', fontWeight: 600 }}>{m.scaledCm1.toFixed(1)}</td>
                    <td>{m.irIntensityKmMol.toFixed(1)}</td>
                    <td>{m.referenceCm1 !== null ? m.referenceCm1.toFixed(0) : '—'}</td>
                    <td style={{ fontFamily: 'var(--font-sans)' }}>{m.symmetryGuess}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        </div>
      </div>
    </div>
  );
}
