Simulation to Reach a Horizontal Asymptote in Ne (Burn-in) up to 20000 GEN
===============================================================================

1) create the simulation file
------------------------------

.. code-block:: slim

  // DEFINE CONDITIONS OF THE GENOME
  
  initialize() {
  	defineConstant("L", asInteger(5e7));
  	defineConstant("MU", 1e-7);
  
  	// MU is the mutation rate per neutral class.
  	initializeMutationRate(2 * MU);
  	initializeRecombinationRate(1e-8);
  	initializeTreeSeq();
  
  	// DEFINE CONDITIONS OF THE SIMULATION
  
  	defineConstant("K", 1000);
  
  	// DEFINE MUTATIONS
  
  	initializeMutationType("m1", 0.5, "f", 0.0);
  	m1.convertToSubstitution = F;
  
  	initializeMutationType("m6", 0.5, "f", 0.0);
  	m6.convertToSubstitution = F;
  
  	// GENOMIC ELEMENT
  
  	initializeGenomicElementType("g1", c(m1, m6), c(0.5, 0.5));
  	initializeGenomicElement(g1, 0, L - 1);
  
  	defineConstant("frequencybins", c(0.01, 0.05, 0.10, 0.20, 0.30, 0.40, 0.50, 0.70, 0.90, 1.00));
  	defineConstant("countmutations_CONTROL", c(200, 100, 50, 30, 20, 10, 10, 10, 20, 50));
  	defineConstant("countneutral", c(340, 70, 30, 20, 20, 10, 10, 0, 10, 0));
  }
  
  // HETEROZYGOSITY CALCULATION
  
  function (float) calcHeterozygosityFromMutations(o subpop, object mutations)
  {
  	if (size(mutations) == 0)
  		return 0.0;
  
  	freqs = sim.mutationFrequencies(subpop, mutations);
  	H = sum(2.0 * freqs * (1.0 - freqs)) / L;
  
  	return H;
  }
  
  // HETEROZYGOSITY FOR m1 ONLY
  
  function (float) calcHeterozygosity_m1(o subpop)
  {
  	mutations = sim.mutationsOfType(m1);
  
  	return calcHeterozygosityFromMutations(subpop, mutations);
  }
  
  // HETEROZYGOSITY FOR m6 ONLY
  
  function (float) calcHeterozygosity_m6(o subpop)
  {
  	mutations = sim.mutationsOfType(m6);
  
  	return calcHeterozygosityFromMutations(subpop, mutations);
  }
  
  // HETEROZYGOSITY FOR m1 AND m6
  
  function (float) calcHeterozygosityNeutral(o subpop)
  {
  	mutations = c(
  		sim.mutationsOfType(m1),
  		sim.mutationsOfType(m6)
  		);
  
  	return calcHeterozygosityFromMutations(subpop, mutations);
  }
  
  // REPORTER
  
  function (void) reportGenotypes(o subpop, string geno_file)
  {
  	mutations = c(
  		sim.mutationsOfType(m1),
  		sim.mutationsOfType(m6)
  		);
  
  	header = "Generation\tPopulation\tMutation_class\tposition\ttag\toriginTick\tinitialFreq\tfrequency\tn_0copies\tn_heterozygous\tn_homozygous";
  	writeFile(geno_file, header + "\n", append=F);
  
  	for (mut in mutations)
  	{
  		n0 = 0;
  		nHet = 0;
  		nHom = 0;
  
  		for (ind in subpop.individuals)
  		{
  			h1_has = ind.genomes[0].containsMutations(mut);
  			h2_has = ind.genomes[1].containsMutations(mut);
  
  			nCopies = asInteger(h1_has) + asInteger(h2_has);
  
  			if (nCopies == 0)
  				n0 = n0 + 1;
  			else if (nCopies == 1)
  				nHet = nHet + 1;
  			else
  				nHom = nHom + 1;
  		}
  
  		if (mut.mutationType == m1)
  			mut_class = "NEUTRAL";
  		else
  			mut_class = "CONTROL";
  
  		mut_tag = -1;
  
  		origin = mut.getValue("originTick");
  		if (isNULL(origin))
  			origin = -1;
  
  		initialFreq = mut.getValue("initialFreq");
  		if (isNULL(initialFreq))
  			initialFreq = -1;
  
  		freq = sim.mutationFrequencies(subpop, mut);
  
  		line = paste(
  			sim.cycle,
  			subpop.name,
  			mut_class,
  			mut.position,
  			mut_tag,
  			origin,
  			initialFreq,
  			freq,
  			n0,
  			nHet,
  			nHom,
  			sep="\t"
  			);
  
  		writeFile(geno_file, line + "\n", append=T);
  	}
  }
  
  ///////////////////////////////////////////////////////////////////////////////////////////////////////
  // SIMULATION BLOCK 1 /////////////////////////////////////////////////////////////////////////////////
  
  1 early() {
  	sim.addSubpop("p1", K);
  	sim.tag = 0;
  
  	outfile = "/lustre/scratch/mhoyosro/project1/PAPER/burning_output/SPF_t0_p1_rep" + rep + ".txt";
  
  	genomes = p1.genomes;
  	genomeCount = size(genomes);
  
  	// ADD CONTROL MUTATION //
  
  	totalmutations_CONTROL = asInteger(sum(countmutations_CONTROL));
  	positions_CONTROL = sample(0:(L - 1), totalmutations_CONTROL);
  	locusIndex_CONTROL = 0;
  
  	for (binIndex in 0:(size(frequencybins) - 1)) {
  		freq = frequencybins[binIndex];
  		n_CONTROL = countmutations_CONTROL[binIndex];
  
  		freq_in_genomes = asInteger(round(freq * genomeCount));
  
  		if (freq_in_genomes < 1)
  			freq_in_genomes = 1;
  
  		if (freq_in_genomes > genomeCount)
  			freq_in_genomes = genomeCount;
  
  		if (n_CONTROL > 0) {
  			for (i in 0:(n_CONTROL - 1)) {
  				pos_CONTROL = positions_CONTROL[locusIndex_CONTROL];
  				carrier_genomes = sample(genomes, freq_in_genomes);
  
  				mut_CONTROL = carrier_genomes.addNewDrawnMutation(m6, pos_CONTROL);
  				mut_CONTROL.tag = sim.tag;
  				mut_CONTROL.setValue("originTick", sim.cycle);
  				mut_CONTROL.setValue("initialFreq", freq);
  
  				sim.tag = sim.tag + 1;
  				locusIndex_CONTROL = locusIndex_CONTROL + 1;
  			}
  		}
  	}
  
  	// ADD NEUTRAL //
  
  	totalmutations_NEUTRAL = asInteger(sum(countneutral));
  	positions_NEUTRAL = sample(0:(L - 1), totalmutations_NEUTRAL);
  	locusIndex_NEUTRAL = 0;
  
  	for (binIndex in 0:(size(frequencybins) - 1)) {
  		freq = frequencybins[binIndex];
  		n_NEUTRAL = countneutral[binIndex];
  
  		freq_in_genomes = asInteger(round(freq * genomeCount));
  
  		if (freq_in_genomes < 1)
  			freq_in_genomes = 1;
  
  		if (freq_in_genomes > genomeCount)
  			freq_in_genomes = genomeCount;
  
  		if (n_NEUTRAL > 0) {
  			for (i in 0:(n_NEUTRAL - 1)) {
  				pos_NEUTRAL = positions_NEUTRAL[locusIndex_NEUTRAL];
  				carrier_genomes = sample(genomes, freq_in_genomes);
  
  				mut_NEUTRAL = carrier_genomes.addNewDrawnMutation(m1, pos_NEUTRAL);
  				mut_NEUTRAL.tag = sim.tag;
  				mut_NEUTRAL.setValue("originTick", sim.cycle);
  				mut_NEUTRAL.setValue("initialFreq", freq);
  
  				sim.tag = sim.tag + 1;
  				locusIndex_NEUTRAL = locusIndex_NEUTRAL + 1;
  			}
  		}
  	}
  
  	// REPORT //
  
  	reportGenotypes(p1, outfile);
  }
  
  ///////////////////////////////////////////////////////////////////////////////////////////////////////
  
  // SIMULATION BLOCK 2 /////////////////////////////////////////////////////////////////////////////////
  
  1:20000 late()
  {
  	H_m1_p1 = calcHeterozygosity_m1(p1);
  	H_m6_p1 = calcHeterozygosity_m6(p1);
  	H_neutral_p1 = calcHeterozygosityNeutral(p1);
  
  	Ne_NEUTRAL_p1 = H_m1_p1 / (4 * MU);
  	Ne_CONTROL_p1 = H_m6_p1 / (4 * MU);
  	Ne_BOTH_p1 = H_neutral_p1 / (8 * MU);
  
  	print("Generation: " + sim.cycle +
  		", ANCESTOR PHASE" +
  		", Census_p1: " + p1.individualCount +
  		", Ne_NEUTRAL_p1: " + Ne_NEUTRAL_p1 +
  		", Ne_CONTROL_p1: " + Ne_CONTROL_p1 +
  		", Ne_BOTH_p1: " + Ne_BOTH_p1);
  
  	file = "/lustre/scratch/mhoyosro/project1/PAPER/burning_output/burn_rep" + rep + ".txt";
  
  	if (sim.cycle == 1) {
  		headers = "Generation\tCensus_p1\tH_m1_p1\tH_m6_p1\tH_neutral_p1\tNe_NEUTRAL_p1\tNe_CONTROL_p1\tNe_BOTH_p1";
  		writeFile(file, headers + "\n", append=F);
  	}
  
  	string = paste(
  		sim.cycle,
  		p1.individualCount,
  		H_m1_p1,
  		H_m6_p1,
  		H_neutral_p1,
  		Ne_NEUTRAL_p1,
  		Ne_CONTROL_p1,
  		Ne_BOTH_p1,
  		sep="\t"
  		);
  
  	writeFile(file, string, append=T);
  
  	if (sim.cycle == 20000) {
  		sim.treeSeqOutput("/lustre/scratch/mhoyosro/project1/PAPER/burning_output/p1_t20000_rep" + rep + ".trees");
  		sim.simulationFinished();
  	}
  }




2) Run the simulation
------------------------

Run the simulation 100 times (100 independent replicates).

.. code-block:: bash

  cd /lustre/scratch/mhoyosro/project1/PAPER
  nano burning_2026.sh

.. code-block:: bash

  #!/bin/bash
  #SBATCH --job-name=BURN
  #SBATCH --output=burning_output/logs/BURN_%A_%a.out
  #SBATCH --error=burning_output/logs/BURN_%A_%a.err
  #SBATCH --partition=nocona
  #SBATCH --nodes=1
  #SBATCH --ntasks=1
  #SBATCH --cpus-per-task=1
  #SBATCH --array=1-100
  #SBATCH --time=24:00:00
  #SBATCH --mem=16G
  
  export PATH=/lustre/work/mhoyosro/software/SLiM-master/build:${PATH}
  
  set -euo pipefail
  
  BASE=/lustre/scratch/mhoyosro/project1/PAPER
  OUT=${BASE}/burning_output
  REP=${SLURM_ARRAY_TASK_ID}
  
  mkdir -p "${OUT}/logs"
  cd "${BASE}"
  SEED=$((410000 + REP))
  slim -s "${SEED}" -d "rep=${REP}" "${BASE}/burning.slim"





3) Plot the stuff
------------------------

.. code-block:: python

  python - <<'PY'
  from pathlib import Path
  
  import numpy as np
  import matplotlib
  
  matplotlib.use("Agg")
  import matplotlib.pyplot as plt
  
  generations = np.arange(1, 20001)
  trajectories = []
  incomplete = []
  
  for rep in range(1, 101):
      path = Path(f"burn_rep{rep}.txt")
      if not path.is_file():
          incomplete.append(rep)
          continue
  
      data = np.atleast_1d(np.genfromtxt(path, delimiter="\t", names=True))
      ne_rep = data["Ne_BOTH_p1"]
  
      if (
          not np.array_equal(data["Generation"], generations)
          or not np.isfinite(ne_rep).all()
      ):
          incomplete.append(rep)
          continue
  
      trajectories.append(ne_rep)
  
  if not trajectories:
      raise SystemExit("No complete replicates found.")
  
  ne = np.stack(trajectories)
  mean_ne = ne.mean(axis=0)
  
  fig, ax = plt.subplots(figsize=(9, 4.5), constrained_layout=True)
  
  ax.plot(
      generations, ne[0],
      color="0.5", alpha=0.20, linewidth=0.6,
      label="Individual replicates",
  )
  ax.plot(
      generations, ne[1:].T,
      color="0.5", alpha=0.20, linewidth=0.6,
  )
  ax.plot(
      generations, mean_ne,
      color="black", linewidth=2,
      label=r"Mean $N_e$ from m1 + m6",
  )
  ax.axhline(1000, color="0.45", linestyle="--", label="Census size")
  
  plateau_ne = mean_ne[-1000:].mean()
  tolerance = 0.01 * plateau_ne
  
  within_band = np.abs(mean_ne - plateau_ne) <= tolerance
  stays_within_band = np.logical_and.accumulate(within_band[::-1])[::-1]
  candidates = np.flatnonzero(stays_within_band[:len(mean_ne) - 999])
  
  if candidates.size:
      plateau_generation = generations[candidates[0]]
      ax.axvline(
          plateau_generation,
          color="#D55E00",
          linestyle=":",
          linewidth=1.8,
          label=f"Plateau onset (gen. {plateau_generation:,})",
      )
      print(f"horizontal asymptote start: generación {plateau_generation:,}")
  else:
      print("No horizontal asymptote..")
  
  ax.set(
      title=f"Neutral burn-in ({len(ne)} complete replicates)",
      xlabel="Generations",
      ylabel="Population size",
      xlim=(generations[0], generations[-1]),
  )
  ax.legend(frameon=False, loc="lower right")
  
  fig.savefig("burnin_20000_all_replicates_Ne_single_panel.png", dpi=300)
  
  print(f"Plotted replicates: {len(ne)}/100")
  print(f"reference Ne (últimas 1.000 generaciones): {plateau_ne:.2f}")
  print(f"Media de Ne en la generación {generations[-1]:,}: {mean_ne[-1]:.2f}")
  
  if incomplete:
      print("Réplicas ausentes o incompletas:", ", ".join(map(str, incomplete)))
  PY


4) The Plot
------------------------


.. image:: _static/burnin_20000_all_replicates_Ne_single_panel.png
   :alt: Descripción de la imagen
   :width: 6000px
   :align: center
