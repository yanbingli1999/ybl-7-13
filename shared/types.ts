export type VariableType = 'cost' | 'duration' | 'revenue' | 'custom';

export type CorrelationType = 'positive' | 'negative' | 'none';

export interface Variable {
  id: string;
  projectId: string;
  name: string;
  type: VariableType;
  min: number;
  max: number;
  mostLikely: number;
  weight: number;
  unit: string;
  createdAt: string;
}

export interface VariableCorrelation {
  id: string;
  projectId: string;
  variableIdA: string;
  variableIdB: string;
  coefficient: number;
  createdAt: string;
  updatedAt: string;
}

export interface Project {
  id: string;
  name: string;
  description: string;
  createdAt: string;
  updatedAt: string;
}

export interface ProjectWithVariables extends Project {
  variables: Variable[];
  correlations: VariableCorrelation[];
}

export interface Percentiles {
  p5: number;
  p25: number;
  p50: number;
  p75: number;
  p95: number;
}

export interface HistogramBin {
  start: number;
  end: number;
  count: number;
}

export interface Histogram {
  bins: HistogramBin[];
}

export interface SensitivityItem {
  variableId: string;
  variableName: string;
  correlation: number;
  contribution: number;
  linkedVariableIds?: string[];
  jointContribution?: number;
}

export interface CorrelationPairImpact {
  variableIdA: string;
  variableIdB: string;
  variableNameA: string;
  variableNameB: string;
  targetCorrelation: number;
  actualSpearman: number;
  actualPearson: number;
  synergyRiskDelta: number;
  synergyRiskPercent: number;
  isAmplifying: boolean;
  isStrong: boolean;
  independentVariance: number;
  jointVariance: number;
}

export interface SimulationResult {
  id: string;
  projectId: string;
  runName: string;
  iterations: number;
  timestamp: string;
  mean: number;
  median: number;
  stdDev: number;
  min: number;
  max: number;
  percentiles: Percentiles;
  lossProbability: number;
  var95: number;
  threshold: number;
  histogram: Histogram;
  sensitivity: SensitivityItem[];
  correlationImpacts?: CorrelationPairImpact[];
  independentStdDev?: number;
  correlationAmplificationFactor?: number;
  samples?: number[];
  variableSamples?: Record<string, number[]>;
}

export interface CompareRecord {
  id: string;
  projectId: string;
  name: string;
  simulationIds: string[];
  createdAt: string;
}

export interface CreateProjectDto {
  name: string;
  description: string;
}

export interface UpdateProjectDto {
  name?: string;
  description?: string;
}

export interface CreateVariableDto {
  name: string;
  type: VariableType;
  min: number;
  max: number;
  mostLikely: number;
  weight: number;
  unit: string;
}

export interface UpdateVariableDto {
  name?: string;
  type?: VariableType;
  min?: number;
  max?: number;
  mostLikely?: number;
  weight?: number;
  unit?: string;
}

export interface CreateCorrelationDto {
  variableIdA: string;
  variableIdB: string;
  coefficient: number;
}

export interface UpdateCorrelationDto {
  coefficient?: number;
}

export interface RunSimulationDto {
  iterations: number;
  threshold: number;
  runName?: string;
}

export interface CreateCompareDto {
  name: string;
  simulationIds: string[];
}
