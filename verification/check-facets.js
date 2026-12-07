"use strict";

function squaredNorm(values) {
  return values.reduce((sum, value) => sum + value * value, 0n);
}

function assert(condition, message) {
  if (!condition) throw new Error(message);
}

function testFacet(residual, coordinates) {
  const size = residual.length;
  const energy = squaredNorm(residual);
  const firstMoment = residual.reduce(
    (sum, value, index) => sum + value * value * coordinates[index], 0n);
  const secondMoment = residual.reduce(
    (sum, value, index) => sum + value * value * coordinates[index] ** 2n, 0n);

  let determinantWeight = 0n;
  let weightedNorm = 0n;
  let meetsBound = false;
  let bases = 0;
  for (let first = 0; first < size; first++) {
    for (let second = first + 1; second < size; second++) {
      const delta = coordinates[second] - coordinates[first];
      const determinant = residual[first] * residual[second] * delta;
      if (determinant === 0n) continue;

      // These are Cramer's rule numerators for the two pivot entries of z.
      const zFirst = residual[second] * (energy * coordinates[second] - firstMoment);
      const zSecond = residual[first] * (firstMoment - energy * coordinates[first]);
      assert(residual[first] * zFirst + residual[second] * zSecond
        === determinant * energy, "Residual inner product");
      assert(residual[first] * coordinates[first] * zFirst
        + residual[second] * coordinates[second] * zSecond
        === determinant * firstMoment, "Coordinate-weighted inner product");

      const displacement = residual.map(value => determinant * value);
      displacement[first] -= zFirst;
      displacement[second] -= zSecond;
      const weight = determinant ** 2n;
      const normNumerator = zFirst ** 2n + zSecond ** 2n;
      assert(squaredNorm(displacement) === normNumerator - weight * energy,
        "Full-loss identity");

      determinantWeight += weight;
      weightedNorm += normNumerator;
      meetsBound ||= squaredNorm(displacement) <= weight * BigInt(size - 2) * energy;
      bases++;
    }
  }
  assert(determinantWeight === energy * secondMoment - firstMoment ** 2n,
    "Cauchy-Binet determinant");
  const bound = BigInt(size - 1) * energy * determinantWeight;
  assert(weightedNorm <= bound && meetsBound, "Determinant-weighted bound");
  return { bases, strict: weightedNorm < bound };
}

let cases = 0;
let pairs = 0;
let strict = 0;
for (let size = 2; size <= 10; size++) {
  for (let trial = 0; trial < 100; trial++) {
    const pattern = index => (2897 * (trial + 1) * (index + 11)
      + 941 * index ** 2 + 13 + trial ** 2) % 5;
    const residual = Array.from({ length: size }, (_, index) =>
      BigInt((1 + pattern(index)) * (index % 2 ? 1 : -1)));
    const coordinates = Array.from({ length: size }, (_, index) =>
      BigInt(index < 2 ? index : pattern(index)));
    const result = testFacet(residual, coordinates);
    cases++;
    pairs += result.bases;
    strict += Number(result.strict);
  }
}
assert(cases === 900 && pairs === 12900 && strict === 740, "Unexpected verification tally");
console.log({ cases, pairs, strict });
