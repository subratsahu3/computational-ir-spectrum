import { useState } from 'react';
import { Activity } from 'lucide-react';
import { ErrorBoundary } from './components/ErrorBoundary';
import { CompIrPanel } from './components/CompIrPanel';

export function App() {
  const [resetCounter, setResetCounter] = useState(0);

  return (
    <ErrorBoundary moduleName="Computational IR Spectrum Prediction" onReset={() => setResetCounter((c) => c + 1)}>
      <div className="app-shell">
        <header className="app-header">
          <div className="header-inner">
            <div className="brand">
              <div className="brand-icon">
                <Activity size={21} />
              </div>
              <div>
                <h1 className="brand-title">Computational IR Spectrum Prediction</h1>
                <p className="brand-subtitle">Mass-weighted Hessian vibrational analysis, scaling factors & 3D normal-mode animation</p>
              </div>
            </div>
            <div className="status-pill" title="100% client-side offline-ready workbench">
              <span className="status-dot" />
              24/7 OFFLINE READY
            </div>
          </div>
        </header>

        <main className="main-content">
          <ErrorBoundary
            key={resetCounter}
            moduleName="Computational IR Spectrum Prediction"
            onReset={() => setResetCounter((c) => c + 1)}
          >
            <CompIrPanel />
          </ErrorBoundary>
        </main>

        <footer className="app-footer">
          Computational IR Spectrum Prediction · Deployed on GitHub Pages · 100% Client-Side Numerical &amp; Analytical Workbench
        </footer>
      </div>
    </ErrorBoundary>
  );
}

export default App;
