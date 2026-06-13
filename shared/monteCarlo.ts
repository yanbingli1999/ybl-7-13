import type {
  Variable, SimulationResult, Percentiles, Histogram, HistogramBin,
  SensitivityItem, VariableCorrelation, CorrelationPairImpact,
} from './types';
import { v4 as uuidv4 } from 'uuid';

export function sampleTriangular(min: number, mostLikely: number, max: number): number {
  if (min > max) [min, max] = [max, min];
  if (mostLikely < min) mostLikely = min;
  if (mostLikely > max) mostLikely = max;

  const u = Math.random();
  const range = max - min;

  if (range === 0) return min;

  const modePos = (mostLikely - min) / range;
  let result: number;

  if (u < modePos) {
    result = min + Math.sqrt(u * range * (mostLikely - min));
  } else {
    result = max - Math.sqrt((1 - u) * range * (max - mostLikely));
  }

  return result;
}

export function triangularInverseCDF(u: number, min: number, mostLikely: number, max: number): number {
  if (u < 0) u = 0;
  if (u > 1) u = 1;
  if (min > max) [min, max] = [max, min];
  if (mostLikely < min) mostLikely = min;
  if (mostLikely > max) mostLikely = max;

  const range = max - min;
  if (range === 0) return min;

  const modePos = (mostLikely - min) / range;
  if (u < modePos) {
    return min + Math.sqrt(u * range * (mostLikely - min));
  } else {
    return max - Math.sqrt((1 - u) * range * (max - mostLikely));
  }
}

export function normalPDF(x: number): number {
  return Math.exp(-0.5 * x * x) / Math.sqrt(2 * Math.PI);
}

export function normalCDF(x: number): number {
  const t = 1 / (1 + 0.2316419 * Math.abs(x));
  const d = 0.3989423 * Math.exp(-x * x / 2);
  const prob = d * t * (0.3193815 + t * (-0.3565638 + t * (1.781478 + t * (-1.821256 + t * 1.330274))));
  return x > 0 ? 1 - prob : prob;
}

export function normalInverseCDF(p: number): number {
  if (p <= 0) return -Infinity;
  if (p >= 1) return Infinity;
  if (p < 0.5) return -normalInverseCDF(1 - p);

  const a = [2.50662823884, -18.61500062529, 41.39119773534, -25.44106049637];
  const b = [-8.47351093090, 23.08336743743, -21.06224101826, 3.13082909833];
  const c = [0.3374754822726147, 0.9761690190917186, 0.1607979714918209, 0.0276438810333863, 0.0038405729373609, 0.0003951896511919, 0.0000321767881768, 0.0000002888167364, 0.0000003960315187];

  const q = p - 0.5;
  const r = q * q;
  let x = q * (((a[3] * r + a[2]) * r + a[1]) * r + a[0]) / ((((b[3] * r + b[2]) * r + b[1]) * r + b[0]) * r + 1);

  if (x > -37.5) {
    const e = normalCDF(x) - p;
    const u = e * Math.sqrt(2 * Math.PI) * Math.exp(0.5 * x * x);
    x -= u / (1 + 0.5 * x * u);
  } else {
    x = Math.log(-Math.log(p)) / 3.5 + c.reduce((acc, val, i) => acc + val * Math.pow(Math.log(-Math.log(p)), i), 0);
  }

  return x;
}

export function choleskyDecomposition(matrix: number[][]): number[][] | null {
  const n = matrix.length;
  const L: number[][] = Array.from({ length: n }, () => new Array(n).fill(0));

  for (let i = 0; i < n; i++) {
    for (let j = 0; j <= i; j++) {
      let sum = 0;
      for (let k = 0; k < j; k++) {
        sum += L[i][k] * L[j][k];
      }

      if (i === j) {
        const diag = matrix[i][i] - sum;
        if (diag <= 0) return null;
        L[i][j] = Math.sqrt(diag);
      } else {
        L[i][j] = (matrix[i][j] - sum) / L[j][j];
      }
    }
  }

  return L;
}

export const MAX_SAFE_CORRELATION = 0.99;
export const MIN_SAFE_CORRELATION = -0.99;

export function clampCorrelation(rho: number): number {
  return Math.max(MIN_SAFE_CORRELATION, Math.min(MAX_SAFE_CORRELATION, rho));
}

export function buildCorrelationMatrix(
  variables: Variable[],
  correlations: VariableCorrelation[]
): { matrix: number[][]; effectiveCoefficients: Map<string, number> } {
  const n = variables.length;
  const matrix: number[][] = Array.from({ length: n }, () => new Array(n).fill(0));
  const effectiveCoefficients = new Map<string, number>();

  const varIndexMap = new Map<string, number>();
  variables.forEach((v, i) => varIndexMap.set(v.id, i));

  for (let i = 0; i < n; i++) {
    matrix[i][i] = 1;
  }

  for (const corr of correlations) {
    const i = varIndexMap.get(corr.variableIdA);
    const j = varIndexMap.get(corr.variableIdB);
    if (i !== undefined && j !== undefined) {
      const rho = clampCorrelation(corr.coefficient);
      matrix[i][j] = rho;
      matrix[j][i] = rho;
      const pairKey = [corr.variableIdA, corr.variableIdB].sort().join('|');
      effectiveCoefficients.set(pairKey, rho);
    }
  }

  return { matrix, effectiveCoefficients };
}

export function makeMatrixPositiveDefinite(matrix: number[][]): number[][] {
  const n = matrix.length;
  const result = matrix.map(row => [...row]);

  let L = choleskyDecomposition(result);
  if (L) return result;

  let eps = 1e-6;
  while (!L && eps < 1) {
    for (let i = 0; i < n; i++) {
      result[i][i] = matrix[i][i] + eps;
    }
    L = choleskyDecomposition(result);
    eps *= 2;
  }

  if (!L) {
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < n; j++) {
        result[i][j] = i === j ? 1 : 0;
      }
    }
  }

  return result;
}

function generateStandardNormalSample(): number {
  let u = 0, v = 0;
  while (u === 0) u = Math.random();
  while (v === 0) v = Math.random();
  return Math.sqrt(-2.0 * Math.log(u)) * Math.cos(2.0 * Math.PI * v);
}

function generateMultivariateNormalSamples(L: number[][], nSamples: number): number[][] {
  const n = L.length;
  const samples: number[][] = [];

  for (let s = 0; s < nSamples; s++) {
    const z: number[] = [];
    for (let i = 0; i < n; i++) {
      z.push(generateStandardNormalSample());
    }

    const x: number[] = new Array(n).fill(0);
    for (let i = 0; i < n; i++) {
      for (let j = 0; j <= i; j++) {
        x[i] += L[i][j] * z[j];
      }
    }

    samples.push(x);
  }

  return samples;
}

export function generateCorrelatedTriangularSamples(
  variables: Variable[],
  correlations: VariableCorrelation[],
  nSamples: number
): { samples: Record<string, number[]>; effectiveRhos: Map<string, number> } {
  const n = variables.length;
  const samples: Record<string, number[]> = {};
  variables.forEach(v => {
    samples[v.id] = new Array(nSamples);
  });

  const effectiveRhos = new Map<string, number>();

  if (n === 0) return { samples, effectiveRhos };

  if (n === 1 || correlations.length === 0) {
    for (let i = 0; i < nSamples; i++) {
      for (const v of variables) {
        samples[v.id][i] = sampleTriangular(v.min, v.mostLikely, v.max);
      }
    }
    return { samples, effectiveRhos };
  }

  const extremePairs = new Map<string, number>();
  const regularCorrelations: VariableCorrelation[] = [];
  const THRESHOLD = 0.9;

  for (const corr of correlations) {
    const pairKey = [corr.variableIdA, corr.variableIdB].sort().join('|');
    const absRho = Math.abs(corr.coefficient);
    if (absRho >= THRESHOLD) {
      extremePairs.set(pairKey, corr.coefficient > 0 ? 1 : -1);
      effectiveRhos.set(pairKey, corr.coefficient > 0 ? 1 : -1);
    } else {
      regularCorrelations.push(corr);
    }
  }

  if (extremePairs.size === 0 || n === 2) {
    if (extremePairs.size === 1 && n === 2) {
      const [vA, vB] = variables;
      const sign = extremePairs.values().next().value;
      for (let i = 0; i < nSamples; i++) {
        const u = Math.random();
        samples[vA.id][i] = triangularInverseCDF(u, vA.min, vA.mostLikely, vA.max);
        const uB = sign > 0 ? u : 1 - u;
        samples[vB.id][i] = triangularInverseCDF(uB, vB.min, vB.mostLikely, vB.max);
      }
      return { samples, effectiveRhos };
    }
  }

  const allCorrelationsForMatrix: VariableCorrelation[] = regularCorrelations.concat(
    correlations.map(c => {
      const pairKey = [c.variableIdA, c.variableIdB].sort().join('|');
      if (extremePairs.has(pairKey)) {
        return { ...c, coefficient: clampCorrelation(c.coefficient) };
      }
      return c;
    })
  );

  const { matrix, effectiveCoefficients } = buildCorrelationMatrix(variables, allCorrelationsForMatrix);
  effectiveCoefficients.forEach((v, k) => {
    if (!effectiveRhos.has(k)) {
      effectiveRhos.set(k, v);
    }
  });

  const pdMatrix = makeMatrixPositiveDefinite(matrix);
  const L = choleskyDecomposition(pdMatrix);
  if (!L) {
    for (let i = 0; i < nSamples; i++) {
      for (const v of variables) {
        samples[v.id][i] = sampleTriangular(v.min, v.mostLikely, v.max);
      }
    }
    return { samples, effectiveRhos };
  }

  const normalSamples = generateMultivariateNormalSamples(L, nSamples);

  for (let i = 0; i < nSamples; i++) {
    const normalSample = normalSamples[i];
    for (let j = 0; j < n; j++) {
      const u = normalCDF(normalSample[j]);
      const v = variables[j];
      samples[v.id][i] = triangularInverseCDF(u, v.min, v.mostLikely, v.max);
    }
  }

  const varIdToIdx = new Map<string, number>();
  variables.forEach((v, i) => varIdToIdx.set(v.id, i));

  for (const [pairKey, sign] of extremePairs) {
    const [idA, idB] = pairKey.split('|');
    const idxA = varIdToIdx.get(idA);
    const idxB = varIdToIdx.get(idB);
    if (idxA === undefined || idxB === undefined) continue;

    const ranksA = rankArray(samples[idA]);
    const ranksB = rankArray(samples[idB]);
    const paired: Array<{ rA: number; rB: number; idx: number }> = [];
    for (let i = 0; i < nSamples; i++) {
      paired.push({ rA: ranksA[i], rB: ranksB[i], idx: i });
    }
    paired.sort((a, b) => a.rA - b.rA);

    const sortB = [...paired].sort((a, b) => sign > 0 ? a.rB - b.rB : b.rB - a.rB);

    const reordered: number[] = new Array(nSamples);
    for (let i = 0; i < nSamples; i++) {
      reordered[paired[i].idx] = samples[idB][sortB[i].idx];
    }

    for (let i = 0; i < nSamples; i++) {
      samples[idB][i] = reordered[i];
    }
  }

  return { samples, effectiveRhos };
}

export function calcMean(arr: number[]): number {
  if (arr.length === 0) return 0;
  return arr.reduce((s, v) => s + v, 0) / arr.length;
}

export function calcMedian(sortedArr: number[]): number {
  if (sortedArr.length === 0) return 0;
  const mid = Math.floor(sortedArr.length / 2);
  if (sortedArr.length % 2 === 0) {
    return (sortedArr[mid - 1] + sortedArr[mid]) / 2;
  }
  return sortedArr[mid];
}

export function calcStdDev(arr: number[], mean: number): number {
  if (arr.length === 0) return 0;
  const variance = arr.reduce((s, v) => s + (v - mean) ** 2, 0) / arr.length;
  return Math.sqrt(variance);
}

export function calcPercentile(sortedArr: number[], p: number): number {
  if (sortedArr.length === 0) return 0;
  const idx = (p / 100) * (sortedArr.length - 1);
  const lo = Math.floor(idx);
  const hi = Math.ceil(idx);
  if (lo === hi) return sortedArr[lo];
  const frac = idx - lo;
  return sortedArr[lo] * (1 - frac) + sortedArr[hi] * frac;
}

export function calcPercentiles(sortedArr: number[]): Percentiles {
  return {
    p5: calcPercentile(sortedArr, 5),
    p25: calcPercentile(sortedArr, 25),
    p50: calcPercentile(sortedArr, 50),
    p75: calcPercentile(sortedArr, 75),
    p95: calcPercentile(sortedArr, 95),
  };
}

export function calcLossProbability(arr: number[], threshold: number): number {
  if (arr.length === 0) return 0;
  const losses = arr.filter(v => v < threshold).length;
  return losses / arr.length;
}

export function buildHistogram(arr: number[], numBins?: number): Histogram {
  if (arr.length === 0) return { bins: [] };

  const min = Math.min(...arr);
  const max = Math.max(...arr);

  if (!numBins) {
    numBins = Math.ceil(Math.log2(arr.length)) + 1;
  }

  const range = max - min || 1;
  const binWidth = range / numBins;

  const bins: HistogramBin[] = [];
  for (let i = 0; i < numBins; i++) {
    bins.push({
      start: min + i * binWidth,
      end: min + (i + 1) * binWidth,
      count: 0,
    });
  }

  for (const v of arr) {
    let idx = Math.floor((v - min) / binWidth);
    if (idx >= numBins) idx = numBins - 1;
    if (idx < 0) idx = 0;
    bins[idx].count++;
  }

  return { bins };
}

export function calcPearsonCorrelation(x: number[], y: number[]): number {
  const n = x.length;
  if (n === 0 || n !== y.length) return 0;

  const meanX = calcMean(x);
  const meanY = calcMean(y);

  let num = 0;
  let denomX = 0;
  let denomY = 0;

  for (let i = 0; i < n; i++) {
    const dx = x[i] - meanX;
    const dy = y[i] - meanY;
    num += dx * dy;
    denomX += dx * dx;
    denomY += dy * dy;
  }

  if (denomX === 0 || denomY === 0) return 0;
  return num / Math.sqrt(denomX * denomY);
}

export function rankArray(arr: number[]): number[] {
  const n = arr.length;
  const indexed = arr.map((v, i) => ({ v, i }));
  indexed.sort((a, b) => a.v - b.v);
  const ranks = new Array(n);

  let i = 0;
  while (i < n) {
    let j = i;
    while (j + 1 < n && indexed[j + 1].v === indexed[i].v) j++;
    const avgRank = (i + j) / 2 + 1;
    for (let k = i; k <= j; k++) {
      ranks[indexed[k].i] = avgRank;
    }
    i = j + 1;
  }

  return ranks;
}

export function calcSpearmanCorrelation(x: number[], y: number[]): number {
  return calcPearsonCorrelation(rankArray(x), rankArray(y));
}

export function calcSensitivity(
  variables: Variable[],
  variableSamples: Record<string, number[]>,
  results: number[]
): SensitivityItem[] {
  const correlations: SensitivityItem[] = variables.map(v => {
    const samples = variableSamples[v.id] || [];
    const corr = calcPearsonCorrelation(samples, results);
    return {
      variableId: v.id,
      variableName: v.name,
      correlation: corr,
      contribution: 0,
    };
  });

  const totalAbs = correlations.reduce((s, c) => s + Math.abs(c.correlation), 0);
  if (totalAbs > 0) {
    correlations.forEach(c => {
      c.contribution = (Math.abs(c.correlation) / totalAbs) * 100;
    });
  }

  correlations.sort((a, b) => b.contribution - a.contribution);
  return correlations;
}

export function calcCorrelationImpacts(
  variables: Variable[],
  correlations: VariableCorrelation[],
  variableSamples: Record<string, number[]>,
  results: number[]
): CorrelationPairImpact[] {
  if (correlations.length === 0) return [];

  const varMap = new Map(variables.map(v => [v.id, v]));
  const nSamples = results.length;
  const totalVariance = calcStdDev(results, calcMean(results));
  const totalVarSq = totalVariance * totalVariance;

  const impacts: CorrelationPairImpact[] = correlations.map(corr => {
    const samplesA = variableSamples[corr.variableIdA] || [];
    const samplesB = variableSamples[corr.variableIdB] || [];

    const actualSpearman = calcSpearmanCorrelation(samplesA, samplesB);
    const actualPearson = calcPearsonCorrelation(samplesA, samplesB);

    const varA = varMap.get(corr.variableIdA);
    const varB = varMap.get(corr.variableIdB);
    const wA = varA?.weight || 0;
    const wB = varB?.weight || 0;

    const meanA = calcMean(samplesA);
    const meanB = calcMean(samplesB);

    let sumIndepVar = 0;
    let sumJointVar = 0;
    for (let i = 0; i < nSamples; i++) {
      const dA = (samplesA[i] - meanA) * wA;
      const dB = (samplesB[i] - meanB) * wB;
      sumIndepVar += dA * dA + dB * dB;
      sumJointVar += (dA + dB) * (dA + dB);
    }
    const independentVariance = sumIndepVar / nSamples;
    const jointVariance = sumJointVar / nSamples;
    const synergyRiskDelta = Math.sqrt(Math.max(0, jointVariance)) - Math.sqrt(Math.max(0, independentVariance));
    const synergyRiskPercent = totalVarSq > 0
      ? ((jointVariance - independentVariance) / totalVarSq) * 100
      : 0;

    const absTarget = Math.abs(corr.coefficient);
    const isStrong = absTarget >= 0.5;
    const isAmplifying = jointVariance > independentVariance;

    return {
      variableIdA: corr.variableIdA,
      variableIdB: corr.variableIdB,
      variableNameA: varA?.name || corr.variableIdA,
      variableNameB: varB?.name || corr.variableIdB,
      targetCorrelation: corr.coefficient,
      actualSpearman,
      actualPearson,
      synergyRiskDelta,
      synergyRiskPercent,
      isAmplifying,
      isStrong,
      independentVariance,
      jointVariance,
    };
  });

  impacts.sort((a, b) => b.synergyRiskPercent - a.synergyRiskPercent);
  return impacts;
}

export function calcIndependentStdDev(variables: Variable[]): number {
  let sumVariance = 0;
  for (const v of variables) {
    const varianceTri = (v.min * v.min + v.mostLikely * v.mostLikely + v.max * v.max
      - v.min * v.mostLikely - v.min * v.max - v.mostLikely * v.max) / 18;
    sumVariance += varianceTri * v.weight * v.weight;
  }
  return Math.sqrt(sumVariance);
}

export interface SimulateOptions {
  iterations: number;
  threshold: number;
  runName?: string;
  correlations?: VariableCorrelation[];
}

export function runMonteCarloSimulation(
  projectId: string,
  variables: Variable[],
  options: SimulateOptions
): SimulationResult {
  const { iterations, threshold, runName, correlations = [] } = options;

  const { samples: variableSamples } = generateCorrelatedTriangularSamples(variables, correlations, iterations);

  const results = new Array(iterations);

  for (let i = 0; i < iterations; i++) {
    let iterResult = 0;
    for (const v of variables) {
      const sample = variableSamples[v.id][i];
      iterResult += sample * v.weight;
    }
    results[i] = iterResult;
  }

  const indepResults = new Array(iterations);
  for (let i = 0; i < iterations; i++) {
    let iterResult = 0;
    for (const v of variables) {
      const sample = sampleTriangular(v.min, v.mostLikely, v.max);
      iterResult += sample * v.weight;
    }
    indepResults[i] = iterResult;
  }

  const sortedResults = [...results].sort((a, b) => a - b);
  const mean = calcMean(results);
  const median = calcMedian(sortedResults);
  const stdDev = calcStdDev(results, mean);
  const percentiles = calcPercentiles(sortedResults);
  const lossProb = calcLossProbability(results, threshold);
  const var95 = percentiles.p5;
  const histogram = buildHistogram(results);
  const sensitivity = calcSensitivity(variables, variableSamples, results);
  const correlationImpacts = calcCorrelationImpacts(variables, correlations, variableSamples, results);
  const independentStdDev = calcStdDev(indepResults, calcMean(indepResults));
  const correlationAmplificationFactor = independentStdDev > 0 ? stdDev / independentStdDev : 1;

  return {
    id: uuidv4(),
    projectId,
    runName: runName || `运行 ${new Date().toLocaleString('zh-CN')}`,
    iterations,
    timestamp: new Date().toISOString(),
    mean,
    median,
    stdDev,
    min: sortedResults[0],
    max: sortedResults[sortedResults.length - 1],
    percentiles,
    lossProbability: lossProb,
    var95,
    threshold,
    histogram,
    sensitivity,
    correlationImpacts,
    independentStdDev,
    correlationAmplificationFactor,
    samples: results,
    variableSamples,
  };
}

export function formatNumber(num: number, decimals = 2): string {
  if (!isFinite(num)) return 'N/A';
  return num.toLocaleString('zh-CN', {
    minimumFractionDigits: decimals,
    maximumFractionDigits: decimals,
  });
}

export function formatPercentage(num: number, decimals = 2): string {
  if (!isFinite(num)) return 'N/A';
  return (num * 100).toLocaleString('zh-CN', {
    minimumFractionDigits: decimals,
    maximumFractionDigits: decimals,
  }) + '%';
}
