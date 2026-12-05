import { describe, expect, it } from 'vitest';
import { computeComputationalIr } from './compIR';

describe('Computational IR Spectrum Prediction', () => {
  it('yields 3N-6 modes for H2O and 3N-5 modes for CO2', () => {
    expect(computeComputationalIr('h2o', 'b3lyp_631gd').modes.length).toBe(3);
    expect(computeComputationalIr('co2', 'b3lyp_631gd').modes.length).toBe(4);
  });
});
