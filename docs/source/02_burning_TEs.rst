Simulation to Reach a Horizontal Asymptote in Ne (Burn-in) -  TEs ADDED
==========================================================================================

1) create the simulation file
------------------------------

.. code-block:: slim

  initialize() {
  	defineConstant("START_TICK", 0);
  	defineConstant("END_TICK", 10000);
  	defineConstant("OUT_DIR", "burn_TE_output");
  
  	defineConstant("START_PREFIX", OUT_DIR + "/burn_TE_rep" + rep + "_t" + START_TICK);
  	defineConstant("END_PREFIX", OUT_DIR + "/burn_TE_rep" + rep + "_t" + END_TICK);
  
  	defineConstant("L", asInteger(5e7));
  	defineConstant("MU", 1e-7);
  
  	// MU is the mutation rate PER neutral class.
  	// m1 and m6 each arise at rate MU because g1 assigns equal weight to both
  	// classes and the total genomic mutation rate is 2*MU. Therefore:
  	//   Ne_m1      = H_m1      / (4*MU)
  	//   Ne_m6      = H_m6      / (4*MU)
  	//   Ne_m1+m6   = H_neutral / (8*MU)
  	// This is "Option A": keep both neutral classes at rate MU and divide the
  	// combined heterozygosity by the combined mutation rate 2*MU.
  	initializeMutationRate(2 * MU);
  	initializeRecombinationRate(1e-8);
  	initializeTreeSeq();
  
  	// DEFINE CONDITIONS OF THE SIMULATION  ////////////////////////////////////////////////////////////
  
  	defineConstant("K", 1000);
  
  	// DEFINE MUTATIONS ////////////////////////////////////////////////////////////////////////////////
  
  	// NEUTRALS //
  	initializeMutationType("m1", 0.5, "f", 0.0);
  	m1.convertToSubstitution = F;
  
  	initializeMutationType("m6", 0.5, "f", 0.0);
  	m6.convertToSubstitution = F;
  
  	// GENOMIC ELEMENT //
  	initializeGenomicElementType("g1", c(m1, m6), c(0.5, 0.5));
  	initializeGenomicElement(g1, 0, L - 1);
  
  	// DNA-TES //
  	// Active TE insertions are assigned s = -0.01. With K approximately 1000,
  	// |Ne*s| is on the order of 10, so purifying selection is deliberately
  	// strong. The model asks whether subdivision, drift and demographic history
  	// can nevertheless generate lineage-specific TE repertoires under strong
  	// purifying selection; s = -0.01 is not claimed as a universal empirical TE
  	// selection coefficient.
  	initializeMutationType("m2", 0.5, "f", -0.01);
  	m2.convertToSubstitution = F;
  	m2.color = "#FF0000";
  
  	initializeMutationType("m3", 1.0, "f", 0.0);
  	m3.convertToSubstitution = F;
  
  	// RNA-TES //
  	initializeMutationType("m4", 0.5, "f", -0.01);
  	m4.convertToSubstitution = F;
  	m4.color = "#9933ff";
  
  	initializeMutationType("m5", 1.0, "f", 0.0);
  	m5.convertToSubstitution = F;
  
  	// LTR retrotransposons //
  	initializeMutationType("m7", 0.5, "f", -0.01);
  	m7.convertToSubstitution = F;
  	m7.color = "#00AA00";
  
  	initializeMutationType("m8", 1.0, "f", 0.0);
  	m8.convertToSubstitution = F;
  
  	// SINE non-autonomous retrotransposons //
  	initializeMutationType("m9", 0.5, "f", -0.01);
  	m9.convertToSubstitution = F;
  	m9.color = "#FFAA00";
  
  	initializeMutationType("m10", 1.0, "f", 0.0);
  	m10.convertToSubstitution = F;
  
  	// DEFINE CONDITIONS OF THE TE MOVILIZATION  //////////////////////////////////////////////////////////////////
  
  	defineConstant("DNAteJumpP", 0.001);		        // DNA_TE jump probability
  	defineConstant("RNAteJumpP", 0.001);		        // RNA_TE jump probability
  	defineConstant("LTRteJumpP", 0.001);		        // LTR jump probability
  	defineConstant("SINEteJumpP", 0.001);		        // SINE jump probability
  	defineConstant("SINE_RNA_ACTIVE_THRESHOLD", 0.60);  // SINEs transpose only when active RNA fraction >= 60%
  	defineConstant("DNAteDisableP", 0.0001);		   // disabling mut probability for DNA_TE
  	defineConstant("RNAteDisableP", 0.0001);             // disabling mut probability for RNA_TE
  	defineConstant("LTRteDisableP", 0.0001);             // disabling mut probability for LTR
  	defineConstant("SINEteDisableP", 0.0001);            // disabling mut probability for SINE
  
  	// DEFINE CONDITIONS OF THE TE LOADING BASED ON THE SFS ////////////////////////////////////////////////////////
  	// Initial TE abundance is specified exclusively by the SFS vectors below.
  	// TEs are not inserted "at random" using a single initial-count constant.
  	// For each TE class, sum(countmutations_*) is the number of ancestral TE
  	// lineages loaded across the ten frequency bins. With the current vectors,
  	// each TE class starts with 500 SFS-defined insertions.
  
  	defineConstant("frequencybins", c(0.01, 0.05, 0.10, 0.20, 0.30, 0.40, 0.50, 0.70, 0.90, 1.00));
  	defineConstant("countmutations_DNA", c(200, 100, 50, 30, 20, 10, 10, 10, 20, 50));
  	defineConstant("countmutations_RNA", c(200, 100, 50, 30, 20, 10, 10, 10, 20, 50));
  	defineConstant("countmutations_LTR", c(200, 100, 50, 30, 20, 10, 10, 10, 20, 50));
  	defineConstant("countmutations_SINE", c(200, 100, 50, 30, 20, 10, 10, 10, 20, 50));
  	defineConstant("countmutations_CONTROL", c(200, 100, 50, 30, 20, 10, 10, 10, 20, 50));
  	defineConstant("countneutral", c(340, 70, 30, 20, 20, 10, 10, 0, 10, 0));
  }
  
  // HETEROZYGOSITY CALCULATION /////////////////////////////////////////////////////////////////////////
  
  function (float) calcHeterozygosityFromMutations(o subpop, object mutations)
  {
  	if (size(mutations) == 0)
  		return 0.0;
  
  	freqs = sim.mutationFrequencies(subpop, mutations);
  
  	H = sum(2.0 * freqs * (1.0 - freqs)) / L;
  
  	return H;
  }
  
  // HETEROZYGOSITY FOR m1 ONLY //
  function (float) calcHeterozygosity_m1(o subpop)
  {
  	mutations = sim.mutationsOfType(m1);
  
  	return calcHeterozygosityFromMutations(subpop, mutations);
  }
  
  // HETEROZYGOSITY FOR m6 ONLY //
  function (float) calcHeterozygosity_m6(o subpop)
  {
  	mutations = sim.mutationsOfType(m6);
  
  	return calcHeterozygosityFromMutations(subpop, mutations);
  }
  
  // HETEROZYGOSITY FOR m1 y m6  TOTAL NEUTRALITY //
  function (float) calcHeterozygosityNeutral(o subpop)
  {
  	mutations = c(
  		sim.mutationsOfType(m1),
  		sim.mutationsOfType(m6)
  		);
  
  	return calcHeterozygosityFromMutations(subpop, mutations);
  }
  
  // HETEROZYGOSITY FOR DNA TEs: m2
  function (float) calcHeterozygosityDNA_TE(o subpop)
  {
  	mutations = sim.mutationsOfType(m2);
  
  	return calcHeterozygosityFromMutations(subpop, mutations);
  }
  
  // HETEROZYGOSITY FOR RNA TEs: m4
  function (float) calcHeterozygosityRNA_TE(o subpop)
  {
  	mutations = sim.mutationsOfType(m4);
  
  	return calcHeterozygosityFromMutations(subpop, mutations);
  }
  
  // HETEROZYGOSITY FOR LTRs: m7
  function (float) calcHeterozygosityLTR_TE(o subpop)
  {
  	mutations = sim.mutationsOfType(m7);
  
  	return calcHeterozygosityFromMutations(subpop, mutations);
  }
  
  // HETEROZYGOSITY FOR SINEs: m9
  function (float) calcHeterozygositySINE_TE(o subpop)
  {
  	mutations = sim.mutationsOfType(m9);
  
  	return calcHeterozygosityFromMutations(subpop, mutations);
  }
  
  // HETEROZYGOSITY FOR ACTIVE TEs: m2 + m4 + m7 + m9
  function (float) calcHeterozygosityTE(o subpop)
  {
  	mutations = c(
  		sim.mutationsOfType(m2),
  		sim.mutationsOfType(m4),
  		sim.mutationsOfType(m7),
  		sim.mutationsOfType(m9)
  		);
  
  	return calcHeterozygosityFromMutations(subpop, mutations);
  }
  
  
  // REPORTER  //////////////////////////////////////////////////////////////////////////////////////////
  function (void) reportGenotypes(o subpop, string geno_file)
  {
  	mutations = c(
  		sim.mutationsOfType(m1),
  		sim.mutationsOfType(m2),
  		sim.mutationsOfType(m4),
  		sim.mutationsOfType(m6),
  		sim.mutationsOfType(m7),
  		sim.mutationsOfType(m9)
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
  		else if (mut.mutationType == m2)
  			mut_class = "DNA_TE";
  		else if (mut.mutationType == m4)
  			mut_class = "RNA_TE";
  		else if (mut.mutationType == m7)
  			mut_class = "LTR_TE";
  		else if (mut.mutationType == m9)
  			mut_class = "SINE_TE";
  		else if (mut.mutationType == m6)
  			mut_class = "CONTROL";
  		else
  			mut_class = "OTHER";
  
  		mut_tag = -1;
  
  		if (mut.mutationType == m2 | mut.mutationType == m4 | mut.mutationType == m7 | mut.mutationType == m9)
  			mut_tag = mut.tag;
  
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
  
  1 early() {
  	if (fileExists(END_PREFIX + ".done"))
  		stop("This segment already has a completed checkpoint.");
  	if (START_TICK > 0)
  		return;
  
  	sim.addSubpop("p1", K);
  	sim.tag = 0;
  
  	outfile = OUT_DIR + "/SPF_t0_p1_rep" + rep + ".txt";
  
  	genomes = p1.genomes;
  	genomeCount = size(genomes);
  
  
  	// ADD DNA-TEs //
  
  	totalmutations_DNA = asInteger(sum(countmutations_DNA));
  	positions_DNA = sample(0:(L - 1), totalmutations_DNA);
  	locusIndex_DNA = 0;
  
  	for (binIndex in 0:(size(frequencybins) - 1)) {
  
  		freq = frequencybins[binIndex];
  		n_TE = countmutations_DNA[binIndex];
  
  		freq_in_genomes = asInteger(round(freq * genomeCount));
  
  		if (freq_in_genomes < 1)
  			freq_in_genomes = 1;
  
  		if (freq_in_genomes > genomeCount)
  			freq_in_genomes = genomeCount;
  
  		if (n_TE > 0) {
  			for (i in 0:(n_TE - 1)) {
  
  				pos_DNA = positions_DNA[locusIndex_DNA];
  				carrier_genomes = sample(genomes, freq_in_genomes);
  
  				mut_DNA = carrier_genomes.addNewDrawnMutation(m2, pos_DNA);
  				mut_DNA.tag = sim.tag;
  				mut_DNA.setValue("originTick", sim.cycle);
  				mut_DNA.setValue("initialFreq", freq);
  
  				sim.tag = sim.tag + 1;
  				locusIndex_DNA = locusIndex_DNA + 1;
  			}
  		}
  	}
  
  	// ADD RNA-TEs //
  
  	totalmutations_RNA = asInteger(sum(countmutations_RNA));
  	positions_RNA = sample(0:(L - 1), totalmutations_RNA);
  	locusIndex_RNA = 0;
  
  	for (binIndex in 0:(size(frequencybins) - 1)) {
  
  		freq = frequencybins[binIndex];
  		n_TE = countmutations_RNA[binIndex];
  
  		freq_in_genomes = asInteger(round(freq * genomeCount));
  
  		if (freq_in_genomes < 1)
  			freq_in_genomes = 1;
  
  		if (freq_in_genomes > genomeCount)
  			freq_in_genomes = genomeCount;
  
  		if (n_TE > 0) {
  			for (i in 0:(n_TE - 1)) {
  
  				pos_RNA = positions_RNA[locusIndex_RNA];
  				carrier_genomes = sample(genomes, freq_in_genomes);
  
  				mut_RNA = carrier_genomes.addNewDrawnMutation(m4, pos_RNA);
  				mut_RNA.tag = sim.tag;
  				mut_RNA.setValue("originTick", sim.cycle);
  				mut_RNA.setValue("initialFreq", freq);
  
  				sim.tag = sim.tag + 1;
  				locusIndex_RNA = locusIndex_RNA + 1;
  			}
  		}
  	}
  
  
  	// ADD LTRs //
  
  	totalmutations_LTR = asInteger(sum(countmutations_LTR));
  	positions_LTR = sample(0:(L - 1), totalmutations_LTR);
  	locusIndex_LTR = 0;
  
  	for (binIndex in 0:(size(frequencybins) - 1)) {
  
  		freq = frequencybins[binIndex];
  		n_TE = countmutations_LTR[binIndex];
  
  		freq_in_genomes = asInteger(round(freq * genomeCount));
  
  		if (freq_in_genomes < 1)
  			freq_in_genomes = 1;
  
  		if (freq_in_genomes > genomeCount)
  			freq_in_genomes = genomeCount;
  
  		if (n_TE > 0) {
  			for (i in 0:(n_TE - 1)) {
  
  				pos_LTR = positions_LTR[locusIndex_LTR];
  				carrier_genomes = sample(genomes, freq_in_genomes);
  
  				mut_LTR = carrier_genomes.addNewDrawnMutation(m7, pos_LTR);
  				mut_LTR.tag = sim.tag;
  				mut_LTR.setValue("originTick", sim.cycle);
  				mut_LTR.setValue("initialFreq", freq);
  
  				sim.tag = sim.tag + 1;
  				locusIndex_LTR = locusIndex_LTR + 1;
  			}
  		}
  	}
  
  	// ADD SINEs //
  
  	totalmutations_SINE = asInteger(sum(countmutations_SINE));
  	positions_SINE = sample(0:(L - 1), totalmutations_SINE);
  	locusIndex_SINE = 0;
  
  	for (binIndex in 0:(size(frequencybins) - 1)) {
  
  		freq = frequencybins[binIndex];
  		n_TE = countmutations_SINE[binIndex];
  
  		freq_in_genomes = asInteger(round(freq * genomeCount));
  
  		if (freq_in_genomes < 1)
  			freq_in_genomes = 1;
  
  		if (freq_in_genomes > genomeCount)
  			freq_in_genomes = genomeCount;
  
  		if (n_TE > 0) {
  			for (i in 0:(n_TE - 1)) {
  
  				pos_SINE = positions_SINE[locusIndex_SINE];
  				carrier_genomes = sample(genomes, freq_in_genomes);
  
  				mut_SINE = carrier_genomes.addNewDrawnMutation(m9, pos_SINE);
  				mut_SINE.tag = sim.tag;
  				mut_SINE.setValue("originTick", sim.cycle);
  				mut_SINE.setValue("initialFreq", freq);
  
  				sim.tag = sim.tag + 1;
  				locusIndex_SINE = locusIndex_SINE + 1;
  			}
  		}
  	}
  
  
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
  
  
  	// ADD NEUTRAL  //
  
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
  
  function (string) checkpointKeys(void)
  {
  	return c("originTick", "initialFreq", "parentTag", "lastJumpTick",
  		"disabledTick", "disabled75FixedTick_p1", "RNA_fixedTick_p1",
  		"LTR_fixedTick_p1", "SINE_fixedTick_p1");
  }
  
  function (void) saveBurnCheckpoint(void)
  {
  	sim.treeSeqOutput(END_PREFIX + ".trees");
  	keys = checkpointKeys();
  	mutations = sim.mutations;
  	rows = string(size(mutations) + 1);
  	rows[0] = asString(sim.tag);
  
  	for (i in seqAlong(mutations))
  	{
  		mut = mutations[i];
  		tag = "-";
  		if (!(mut.mutationType == m1 | mut.mutationType == m6) |
  			!isNULL(mut.getValue("originTick")))
  			tag = asString(mut.tag);
  
  		fields = c(asString(mut.id), asString(mut.mutationType.id),
  			asString(mut.position), tag);
  		for (key in keys)
  		{
  			value = mut.getValue(key);
  			fields = c(fields, isNULL(value) ? "-" else asString(value));
  		}
  		rows[i + 1] = paste(fields, sep="\t");
  	}
  
  	if (!writeFile(END_PREFIX + ".state.tsv", rows))
  		stop("Failed to write checkpoint metadata.");
  	if (!writeFile(END_PREFIX + ".done", asString(sim.cycle)))
  		stop("Failed to write checkpoint completion marker.");
  }
  
  1 late()
  {
  	if (START_TICK == 0)
  		return;
  
  	if (!fileExists(START_PREFIX + ".done"))
  		stop("The preceding segment has no completed checkpoint.");
  
  	sim.readFromPopulationFile(START_PREFIX + ".trees");
  	if (sim.cycle != START_TICK | size(sim.subpopulations) != 1)
  		stop("Unexpected cycle or population count in checkpoint.");
  	if (p1.individualCount != K)
  		stop("Unexpected p1 census in checkpoint.");
  
  	rows = readFile(START_PREFIX + ".state.tsv");
  	mutations = sim.mutations;
  	if (size(rows) != size(mutations) + 1)
  		stop("Checkpoint mutation count does not match metadata.");
  
  	sim.tag = asInteger(rows[0]);
  	keys = checkpointKeys();
  	if (size(mutations) > 0)
  	{
  		stateRows = rows[1:(size(rows) - 1)];
  		ids = integer(size(stateRows));
  		for (i in seqAlong(stateRows))
  			ids[i] = asInteger(strsplit(stateRows[i], "\t")[0]);
  		indices = match(mutations.id, ids);
  		if (any(indices < 0) | size(unique(indices)) != size(mutations))
  			stop("Checkpoint mutation IDs do not match metadata.");
  
  		for (i in seqAlong(mutations))
  		{
  			mut = mutations[i];
  			fields = strsplit(stateRows[indices[i]], "\t");
  			if (size(fields) != size(keys) + 4)
  				stop("Malformed checkpoint metadata row.");
  			if (asInteger(fields[1]) != mut.mutationType.id |
  				asInteger(fields[2]) != mut.position)
  				stop("Checkpoint mutation type or position mismatch.");
  
  			if (fields[3] != "-")
  				mut.tag = asInteger(fields[3]);
  
  			for (j in seqAlong(keys))
  			{
  				value = fields[j + 4];
  				if (value == "-")
  					next;
  				if (keys[j] == "initialFreq")
  					mut.setValue(keys[j], asFloat(value));
  				else
  					mut.setValue(keys[j], asInteger(value));
  			}
  		}
  	}
  	catn("Resumed replicate " + rep + " at tick " + START_TICK + ".");
  }
  
  // TE MOBILIZATION ///////////////////////////////////////////
  
  late() {
  	if (sim.cycle <= START_TICK)
  		return;
  
  	for (individual in sim.subpopulations.individuals)
  	{
  		for (genome in individual.genomes)
  		{
  
  			// DNA TEs: (cut-and-paste movement) //
  
  			DNA_tes = genome.mutationsOfType(m2);
  			DNA_teCount = size(DNA_tes);
  
  			DNA_jumpCount = DNA_teCount ? rpois(1, DNA_teCount * DNAteJumpP) else 0;
  
  			if (DNA_jumpCount > DNA_teCount)
  				DNA_jumpCount = DNA_teCount;
  
  			if (DNA_jumpCount > 0)
  			{
  				DNA_jumpTEs = sample(DNA_tes, DNA_jumpCount);
  
  				for (DNA_te in DNA_jumpTEs)
  				{
  					old_tag = DNA_te.tag;
  
  					old_origin = DNA_te.getValue("originTick");
  					if (isNULL(old_origin))
  						old_origin = sim.cycle;
  
  					old_initialFreq = DNA_te.getValue("initialFreq");
  					if (isNULL(old_initialFreq))
  						old_initialFreq = -1;
  
  					DNA_pos = rdunif(1, 0, L - 1);
  
  					// remove original copy
  					genome.removeMutations(DNA_te);
  
  					// insert the same TE identity at a new position
  					DNA_jumpTE = genome.addNewDrawnMutation(m2, DNA_pos);
  					DNA_jumpTE.tag = old_tag;
  					DNA_jumpTE.setValue("originTick", old_origin);
  					DNA_jumpTE.setValue("initialFreq", old_initialFreq);
  					DNA_jumpTE.setValue("lastJumpTick", sim.cycle);
  				}
  			}
  
  			// RNA TEs: (copy-and-paste movement) //
  
  			RNA_tes = genome.mutationsOfType(m4);
  			RNA_teCount = size(RNA_tes);
  
  			RNA_jumpCount = RNA_teCount ? rpois(1, RNA_teCount * RNAteJumpP) else 0;
  
  			if (RNA_jumpCount > RNA_teCount)
  				RNA_jumpCount = RNA_teCount;
  
  			if (RNA_jumpCount > 0)
  			{
  				RNA_jumpTEs = sample(RNA_tes, RNA_jumpCount);
  
  				for (RNA_te in RNA_jumpTEs)
  				{
  					RNA_pos = rdunif(1, 0, L - 1);
  
  					// create a new RNA TE copy
  					RNA_jumpTE = genome.addNewDrawnMutation(m4, RNA_pos);
  
  					// new RNA copy gets a new identity
  					RNA_jumpTE.tag = sim.tag;
  					RNA_jumpTE.setValue("originTick", sim.cycle);
  
  					// this is a new transposition event, not part of the initial SFS
  					RNA_jumpTE.setValue("initialFreq", -1);
  					RNA_jumpTE.setValue("parentTag", RNA_te.tag);
  					RNA_jumpTE.setValue("lastJumpTick", sim.cycle);
  
  					sim.tag = sim.tag + 1;
  				}
  			}
  
  			// LTRs: retrotransposons, copy-and-paste like RNA TEs //
  
  			LTR_tes = genome.mutationsOfType(m7);
  			LTR_teCount = size(LTR_tes);
  
  			LTR_jumpCount = LTR_teCount ? rpois(1, LTR_teCount * LTRteJumpP) else 0;
  
  			if (LTR_jumpCount > LTR_teCount)
  				LTR_jumpCount = LTR_teCount;
  
  			if (LTR_jumpCount > 0)
  			{
  				LTR_jumpTEs = sample(LTR_tes, LTR_jumpCount);
  
  				for (LTR_te in LTR_jumpTEs)
  				{
  					LTR_pos = rdunif(1, 0, L - 1);
  
  					LTR_jumpTE = genome.addNewDrawnMutation(m7, LTR_pos);
  					LTR_jumpTE.tag = sim.tag;
  					LTR_jumpTE.setValue("originTick", sim.cycle);
  					LTR_jumpTE.setValue("initialFreq", -1);
  					LTR_jumpTE.setValue("parentTag", LTR_te.tag);
  					LTR_jumpTE.setValue("lastJumpTick", sim.cycle);
  
  					sim.tag = sim.tag + 1;
  				}
  			}
  
  			// SINEs: non-autonomous, mobilize only if active RNA fraction >= 60% //
  
  			active_RNA_for_SINE = size(genome.mutationsOfType(m4));
  			disabled_RNA_for_SINE = size(genome.mutationsOfType(m5));
  			total_RNA_for_SINE = active_RNA_for_SINE + disabled_RNA_for_SINE;
  
  			RNA_active_fraction_for_SINE = 0.0;
  			if (total_RNA_for_SINE > 0)
  				RNA_active_fraction_for_SINE = active_RNA_for_SINE / total_RNA_for_SINE;
  
  			if (RNA_active_fraction_for_SINE >= SINE_RNA_ACTIVE_THRESHOLD)
  			{
  				SINE_tes = genome.mutationsOfType(m9);
  				SINE_teCount = size(SINE_tes);
  
  				SINE_jumpCount = SINE_teCount ? rpois(1, SINE_teCount * SINEteJumpP) else 0;
  
  				if (SINE_jumpCount > SINE_teCount)
  					SINE_jumpCount = SINE_teCount;
  
  				if (SINE_jumpCount > 0)
  				{
  					SINE_jumpTEs = sample(SINE_tes, SINE_jumpCount);
  
  					for (SINE_te in SINE_jumpTEs)
  					{
  						SINE_pos = rdunif(1, 0, L - 1);
  
  						SINE_jumpTE = genome.addNewDrawnMutation(m9, SINE_pos);
  						SINE_jumpTE.tag = sim.tag;
  						SINE_jumpTE.setValue("originTick", sim.cycle);
  						SINE_jumpTE.setValue("initialFreq", -1);
  						SINE_jumpTE.setValue("parentTag", SINE_te.tag);
  						SINE_jumpTE.setValue("lastJumpTick", sim.cycle);
  
  						sim.tag = sim.tag + 1;
  					}
  				}
  			}
  		}
  	}
  }
  
  ///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////// DISABLING TEs /////////////////////////////////////////////////////////
  
  modifyChild()
  {
  	for (genome in child.genomes)
  	{
  
  		// DISABLE DNA-TEs //
  
  		DNA_tes = genome.mutationsOfType(m2);
  		DNA_teCount = size(DNA_tes);
  
  		DNA_mutatedCount = DNA_teCount ? rpois(1, DNA_teCount * DNAteDisableP) else 0;
  
  		if (DNA_mutatedCount > DNA_teCount)
  			DNA_mutatedCount = DNA_teCount;
  
  		if (DNA_mutatedCount > 0)
  		{
  			DNA_mutatedTEs = sample(DNA_tes, DNA_mutatedCount);
  			DNA_active_to_remove = c();
  
  			for (DNA_te in DNA_mutatedTEs)
  			{
  				old_tag = DNA_te.tag;
  
  				old_origin = DNA_te.getValue("originTick");
  				if (isNULL(old_origin))
  					old_origin = -1;
  
  				old_initialFreq = DNA_te.getValue("initialFreq");
  				if (isNULL(old_initialFreq))
  					old_initialFreq = -1;
  
  				all_disabled_DNA_tes = sim.mutationsOfType(m3);
  				disabled_DNA_TEs = all_disabled_DNA_tes[
  					all_disabled_DNA_tes.tag == old_tag
  					];
  
  				if (size(disabled_DNA_TEs))
  				{
  					genome.addMutations(disabled_DNA_TEs);
  				}
  				else
  				{
  					new_disabled_DNA = genome.addNewDrawnMutation(m3, DNA_te.position);
  					new_disabled_DNA.tag = old_tag;
  					new_disabled_DNA.setValue("originTick", old_origin);
  					new_disabled_DNA.setValue("initialFreq", old_initialFreq);
  					new_disabled_DNA.setValue("disabledTick", sim.cycle);
  				}
  
  				DNA_active_to_remove = c(DNA_active_to_remove, DNA_te);
  			}
  
  			genome.removeMutations(DNA_active_to_remove);
  		}
  
  
  		// DISABLE RNA-TEs //
  
  		RNA_tes = genome.mutationsOfType(m4);
  		RNA_teCount = size(RNA_tes);
  
  		RNA_mutatedCount = RNA_teCount ? rpois(1, RNA_teCount * RNAteDisableP) else 0;
  
  		if (RNA_mutatedCount > RNA_teCount)
  			RNA_mutatedCount = RNA_teCount;
  
  		if (RNA_mutatedCount > 0)
  		{
  			RNA_mutatedTEs = sample(RNA_tes, RNA_mutatedCount);
  			RNA_active_to_remove = c();
  
  			for (RNA_te in RNA_mutatedTEs)
  			{
  				old_tag = RNA_te.tag;
  
  				old_origin = RNA_te.getValue("originTick");
  				if (isNULL(old_origin))
  					old_origin = -1;
  
  				old_initialFreq = RNA_te.getValue("initialFreq");
  				if (isNULL(old_initialFreq))
  					old_initialFreq = -1;
  
  				all_disabled_RNA_tes = sim.mutationsOfType(m5);
  				disabled_RNA_TEs = all_disabled_RNA_tes[
  					all_disabled_RNA_tes.tag == old_tag
  					];
  
  				if (size(disabled_RNA_TEs))
  				{
  					genome.addMutations(disabled_RNA_TEs);
  				}
  				else
  				{
  					new_disabled_RNA = genome.addNewDrawnMutation(m5, RNA_te.position);
  					new_disabled_RNA.tag = old_tag;
  					new_disabled_RNA.setValue("originTick", old_origin);
  					new_disabled_RNA.setValue("initialFreq", old_initialFreq);
  					new_disabled_RNA.setValue("disabledTick", sim.cycle);
  				}
  
  				RNA_active_to_remove = c(RNA_active_to_remove, RNA_te);
  			}
  
  			genome.removeMutations(RNA_active_to_remove);
  		}
  
  		// DISABLE LTRs //
  
  		LTR_tes = genome.mutationsOfType(m7);
  		LTR_teCount = size(LTR_tes);
  
  		LTR_mutatedCount = LTR_teCount ? rpois(1, LTR_teCount * LTRteDisableP) else 0;
  
  		if (LTR_mutatedCount > LTR_teCount)
  			LTR_mutatedCount = LTR_teCount;
  
  		if (LTR_mutatedCount > 0)
  		{
  			LTR_mutatedTEs = sample(LTR_tes, LTR_mutatedCount);
  			LTR_active_to_remove = c();
  
  			for (LTR_te in LTR_mutatedTEs)
  			{
  				old_tag = LTR_te.tag;
  
  				old_origin = LTR_te.getValue("originTick");
  				if (isNULL(old_origin))
  					old_origin = -1;
  
  				old_initialFreq = LTR_te.getValue("initialFreq");
  				if (isNULL(old_initialFreq))
  					old_initialFreq = -1;
  
  				all_disabled_LTR_tes = sim.mutationsOfType(m8);
  				disabled_LTR_TEs = all_disabled_LTR_tes[
  					all_disabled_LTR_tes.tag == old_tag
  					];
  
  				if (size(disabled_LTR_TEs))
  				{
  					genome.addMutations(disabled_LTR_TEs);
  				}
  				else
  				{
  					new_disabled_LTR = genome.addNewDrawnMutation(m8, LTR_te.position);
  					new_disabled_LTR.tag = old_tag;
  					new_disabled_LTR.setValue("originTick", old_origin);
  					new_disabled_LTR.setValue("initialFreq", old_initialFreq);
  					new_disabled_LTR.setValue("disabledTick", sim.cycle);
  				}
  
  				LTR_active_to_remove = c(LTR_active_to_remove, LTR_te);
  			}
  
  			genome.removeMutations(LTR_active_to_remove);
  		}
  
  		// DISABLE SINEs //
  
  		SINE_tes = genome.mutationsOfType(m9);
  		SINE_teCount = size(SINE_tes);
  
  		SINE_mutatedCount = SINE_teCount ? rpois(1, SINE_teCount * SINEteDisableP) else 0;
  
  		if (SINE_mutatedCount > SINE_teCount)
  			SINE_mutatedCount = SINE_teCount;
  
  		if (SINE_mutatedCount > 0)
  		{
  			SINE_mutatedTEs = sample(SINE_tes, SINE_mutatedCount);
  			SINE_active_to_remove = c();
  
  			for (SINE_te in SINE_mutatedTEs)
  			{
  				old_tag = SINE_te.tag;
  
  				old_origin = SINE_te.getValue("originTick");
  				if (isNULL(old_origin))
  					old_origin = -1;
  
  				old_initialFreq = SINE_te.getValue("initialFreq");
  				if (isNULL(old_initialFreq))
  					old_initialFreq = -1;
  
  				all_disabled_SINE_tes = sim.mutationsOfType(m10);
  				disabled_SINE_TEs = all_disabled_SINE_tes[
  					all_disabled_SINE_tes.tag == old_tag
  					];
  
  				if (size(disabled_SINE_TEs))
  				{
  					genome.addMutations(disabled_SINE_TEs);
  				}
  				else
  				{
  					new_disabled_SINE = genome.addNewDrawnMutation(m10, SINE_te.position);
  					new_disabled_SINE.tag = old_tag;
  					new_disabled_SINE.setValue("originTick", old_origin);
  					new_disabled_SINE.setValue("initialFreq", old_initialFreq);
  					new_disabled_SINE.setValue("disabledTick", sim.cycle);
  				}
  
  				SINE_active_to_remove = c(SINE_active_to_remove, SINE_te);
  			}
  
  			genome.removeMutations(SINE_active_to_remove);
  		}
  
  	}
  
  	return T;
  }
  
  
  ///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////// COUNTING FUNCTION /////////////////////////////////////////////////////
  
  function (void) countTEsInPop(o subpop, string popname)
  {
  	genomeCount = size(subpop.genomes);
  
  	DNA_tes = sim.mutationsOfType(m2);
  	RNA_tes = sim.mutationsOfType(m4);
  	LTR_tes = sim.mutationsOfType(m7);
  	SINE_tes = sim.mutationsOfType(m9);
  	DNA_disabled = sim.mutationsOfType(m3);
  	RNA_disabled = sim.mutationsOfType(m5);
  	LTR_disabled = sim.mutationsOfType(m8);
  	SINE_disabled = sim.mutationsOfType(m10);
  
  	///////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  	// DNA-TEs COUNTED BY TAG /////////////////////////////////////////////////////////////////////////////////////////
  
  	all_DNA = c(DNA_tes, DNA_disabled);
  	processed_DNA_tags = c();
  
  	for (DNA_any in all_DNA)
  	{
  		current_tag = DNA_any.tag;
  
  		if (size(processed_DNA_tags) > 0)
  		{
  			if (any(processed_DNA_tags == current_tag))
  				next;
  		}
  
  		processed_DNA_tags = c(processed_DNA_tags, current_tag);
  
  		active_match = c();
  		disabled_match = c();
  
  		if (size(DNA_tes) > 0)
  			active_match = DNA_tes[DNA_tes.tag == current_tag];
  
  		if (size(DNA_disabled) > 0)
  			disabled_match = DNA_disabled[DNA_disabled.tag == current_tag];
  
  		active_copies = 0;
  		disabled_copies = 0;
  
  		if (size(active_match) > 0)
  			active_copies = sum(sim.mutationCounts(subpop, active_match));
  
  		if (size(disabled_match) > 0)
  			disabled_copies = sum(sim.mutationCounts(subpop, disabled_match));
  
  		total_copies = active_copies + disabled_copies;
  
  		if (total_copies == 0)
  			next;
  
  		all_matches = c(active_match, disabled_match);
  
  		// Count genomes carrying at least one copy of this TE tag.
  		// This prevents carrier_frequency from ever being > 1.
  		carrier_genomes = 0;
  
  		for (hap in subpop.genomes)
  		{
  			has_TE = F;
  
  			for (m in all_matches)
  			{
  				if (hap.containsMutations(m))
  				{
  					has_TE = T;
  					break;
  				}
  			}
  
  			if (has_TE)
  				carrier_genomes = carrier_genomes + 1;
  		}
  
  		carrier_frequency = carrier_genomes / genomeCount;
  
  		active_percent = total_copies > 0 ? active_copies / total_copies * 100.0 else 0.0;
  		disabled_percent = total_copies > 0 ? disabled_copies / total_copies * 100.0 else 0.0;
  
  		origin = DNA_any.getValue("originTick");
  		if (isNULL(origin))
  			origin = -1;
  
  		disabledTick = DNA_any.getValue("disabledTick");
  		if (isNULL(disabledTick))
  			disabledTick = -1;
  
  		// First tick where DNA-TE is fixed as carrier_frequency = 1
  		// and at least 75% of its copies are disabled.
  		disabled75FixedTick = DNA_any.getValue("disabled75FixedTick_" + popname);
  
  		if (isNULL(disabled75FixedTick) & carrier_genomes == genomeCount & disabled_percent >= 75.0)
  		{
  			disabled75FixedTick = sim.cycle;
  
  			for (m in all_matches)
  				m.setValue("disabled75FixedTick_" + popname, disabled75FixedTick);
  		}
  
  		if (isNULL(disabled75FixedTick))
  			disabled75FixedTick = -1;
  
  		catn("Generation " + sim.cycle +
  			", DNA_TE_" + popname +
  			", tag " + current_tag +
  			", originTick " + origin +
  			", disabledTick " + disabledTick +
  			", disabled75FixedTick " + disabled75FixedTick +
  			", carrier_frequency " + format("%0.5f", carrier_frequency) +
  			", active_copies " + active_copies +
  			", disabled_copies " + disabled_copies +
  			", active " + format("%0.2f", active_percent) + "%" +
  			", disabled " + format("%0.2f", disabled_percent) + "%");
  	}
  
  	///////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  	// RNA-TEs COUNTED BY TAG /////////////////////////////////////////////////////////////////////////////////////////
  
  	all_RNA = c(RNA_tes, RNA_disabled);
  	processed_RNA_tags = c();
  
  	for (RNA_any in all_RNA)
  	{
  		current_tag = RNA_any.tag;
  
  		if (size(processed_RNA_tags) > 0)
  		{
  			if (any(processed_RNA_tags == current_tag))
  				next;
  		}
  
  		processed_RNA_tags = c(processed_RNA_tags, current_tag);
  
  		active_match = c();
  		disabled_match = c();
  
  		if (size(RNA_tes) > 0)
  			active_match = RNA_tes[RNA_tes.tag == current_tag];
  
  		if (size(RNA_disabled) > 0)
  			disabled_match = RNA_disabled[RNA_disabled.tag == current_tag];
  
  		active_copies = 0;
  		disabled_copies = 0;
  
  		if (size(active_match) > 0)
  			active_copies = sum(sim.mutationCounts(subpop, active_match));
  
  		if (size(disabled_match) > 0)
  			disabled_copies = sum(sim.mutationCounts(subpop, disabled_match));
  
  		total_copies = active_copies + disabled_copies;
  
  		if (total_copies == 0)
  			next;
  
  		all_matches = c(active_match, disabled_match);
  
  		// Count genomes carrying at least one copy of this RNA-TE tag.
  		carrier_genomes = 0;
  
  		for (hap in subpop.genomes)
  		{
  			has_TE = F;
  
  			for (m in all_matches)
  			{
  				if (hap.containsMutations(m))
  				{
  					has_TE = T;
  					break;
  				}
  			}
  
  			if (has_TE)
  				carrier_genomes = carrier_genomes + 1;
  		}
  
  		carrier_frequency = carrier_genomes / genomeCount;
  
  		active_percent = total_copies > 0 ? active_copies / total_copies * 100.0 else 0.0;
  		disabled_percent = total_copies > 0 ? disabled_copies / total_copies * 100.0 else 0.0;
  
  		origin = RNA_any.getValue("originTick");
  		if (isNULL(origin))
  			origin = -1;
  
  		disabledTick = RNA_any.getValue("disabledTick");
  		if (isNULL(disabledTick))
  			disabledTick = -1;
  
  		// First tick where RNA-TE reaches carrier fixation.
  		RNA_fixedTick = RNA_any.getValue("RNA_fixedTick_" + popname);
  
  		if (isNULL(RNA_fixedTick) & carrier_genomes == genomeCount)
  		{
  			RNA_fixedTick = sim.cycle;
  
  			for (m in all_matches)
  				m.setValue("RNA_fixedTick_" + popname, RNA_fixedTick);
  		}
  
  		if (isNULL(RNA_fixedTick))
  			RNA_fixedTick = -1;
  
  		catn("Generation " + sim.cycle +
  			", RNA_TE_" + popname +
  			", tag " + current_tag +
  			", originTick " + origin +
  			", disabledTick " + disabledTick +
  			", RNA_fixedTick " + RNA_fixedTick +
  			", carrier_frequency " + format("%0.5f", carrier_frequency) +
  			", active_copies " + active_copies +
  			", disabled_copies " + disabled_copies +
  			", active " + format("%0.2f", active_percent) + "%" +
  			", disabled " + format("%0.2f", disabled_percent) + "%");
  	}
  	///////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  	// LTRs COUNTED BY TAG /////////////////////////////////////////////////////////////////////////////////////////
  
  	all_LTR = c(LTR_tes, LTR_disabled);
  	processed_LTR_tags = c();
  
  	for (LTR_any in all_LTR)
  	{
  		current_tag = LTR_any.tag;
  
  		if (size(processed_LTR_tags) > 0)
  		{
  			if (any(processed_LTR_tags == current_tag))
  				next;
  		}
  
  		processed_LTR_tags = c(processed_LTR_tags, current_tag);
  
  		active_match = c();
  		disabled_match = c();
  
  		if (size(LTR_tes) > 0)
  			active_match = LTR_tes[LTR_tes.tag == current_tag];
  
  		if (size(LTR_disabled) > 0)
  			disabled_match = LTR_disabled[LTR_disabled.tag == current_tag];
  
  		active_copies = 0;
  		disabled_copies = 0;
  
  		if (size(active_match) > 0)
  			active_copies = sum(sim.mutationCounts(subpop, active_match));
  
  		if (size(disabled_match) > 0)
  			disabled_copies = sum(sim.mutationCounts(subpop, disabled_match));
  
  		total_copies = active_copies + disabled_copies;
  
  		if (total_copies == 0)
  			next;
  
  		all_matches = c(active_match, disabled_match);
  
  		// Count genomes carrying at least one copy of this LTR-TE tag.
  		carrier_genomes = 0;
  
  		for (hap in subpop.genomes)
  		{
  			has_TE = F;
  
  			for (m in all_matches)
  			{
  				if (hap.containsMutations(m))
  				{
  					has_TE = T;
  					break;
  				}
  			}
  
  			if (has_TE)
  				carrier_genomes = carrier_genomes + 1;
  		}
  
  		carrier_frequency = carrier_genomes / genomeCount;
  
  		active_percent = total_copies > 0 ? active_copies / total_copies * 100.0 else 0.0;
  		disabled_percent = total_copies > 0 ? disabled_copies / total_copies * 100.0 else 0.0;
  
  		origin = LTR_any.getValue("originTick");
  		if (isNULL(origin))
  			origin = -1;
  
  		disabledTick = LTR_any.getValue("disabledTick");
  		if (isNULL(disabledTick))
  			disabledTick = -1;
  
  		// First tick where LTR-TE reaches carrier fixation.
  		LTR_fixedTick = LTR_any.getValue("LTR_fixedTick_" + popname);
  
  		if (isNULL(LTR_fixedTick) & carrier_genomes == genomeCount)
  		{
  			LTR_fixedTick = sim.cycle;
  
  			for (m in all_matches)
  				m.setValue("LTR_fixedTick_" + popname, LTR_fixedTick);
  		}
  
  		if (isNULL(LTR_fixedTick))
  			LTR_fixedTick = -1;
  
  		catn("Generation " + sim.cycle +
  			", LTR_TE_" + popname +
  			", tag " + current_tag +
  			", originTick " + origin +
  			", disabledTick " + disabledTick +
  			", LTR_fixedTick " + LTR_fixedTick +
  			", carrier_frequency " + format("%0.5f", carrier_frequency) +
  			", active_copies " + active_copies +
  			", disabled_copies " + disabled_copies +
  			", active " + format("%0.2f", active_percent) + "%" +
  			", disabled " + format("%0.2f", disabled_percent) + "%");
  	}
  	///////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  	// SINEs COUNTED BY TAG /////////////////////////////////////////////////////////////////////////////////////////
  
  	all_SINE = c(SINE_tes, SINE_disabled);
  	processed_SINE_tags = c();
  
  	for (SINE_any in all_SINE)
  	{
  		current_tag = SINE_any.tag;
  
  		if (size(processed_SINE_tags) > 0)
  		{
  			if (any(processed_SINE_tags == current_tag))
  				next;
  		}
  
  		processed_SINE_tags = c(processed_SINE_tags, current_tag);
  
  		active_match = c();
  		disabled_match = c();
  
  		if (size(SINE_tes) > 0)
  			active_match = SINE_tes[SINE_tes.tag == current_tag];
  
  		if (size(SINE_disabled) > 0)
  			disabled_match = SINE_disabled[SINE_disabled.tag == current_tag];
  
  		active_copies = 0;
  		disabled_copies = 0;
  
  		if (size(active_match) > 0)
  			active_copies = sum(sim.mutationCounts(subpop, active_match));
  
  		if (size(disabled_match) > 0)
  			disabled_copies = sum(sim.mutationCounts(subpop, disabled_match));
  
  		total_copies = active_copies + disabled_copies;
  
  		if (total_copies == 0)
  			next;
  
  		all_matches = c(active_match, disabled_match);
  
  		// Count genomes carrying at least one copy of this SINE-TE tag.
  		carrier_genomes = 0;
  
  		for (hap in subpop.genomes)
  		{
  			has_TE = F;
  
  			for (m in all_matches)
  			{
  				if (hap.containsMutations(m))
  				{
  					has_TE = T;
  					break;
  				}
  			}
  
  			if (has_TE)
  				carrier_genomes = carrier_genomes + 1;
  		}
  
  		carrier_frequency = carrier_genomes / genomeCount;
  
  		active_percent = total_copies > 0 ? active_copies / total_copies * 100.0 else 0.0;
  		disabled_percent = total_copies > 0 ? disabled_copies / total_copies * 100.0 else 0.0;
  
  		origin = SINE_any.getValue("originTick");
  		if (isNULL(origin))
  			origin = -1;
  
  		disabledTick = SINE_any.getValue("disabledTick");
  		if (isNULL(disabledTick))
  			disabledTick = -1;
  
  		// First tick where SINE-TE reaches carrier fixation.
  		SINE_fixedTick = SINE_any.getValue("SINE_fixedTick_" + popname);
  
  		if (isNULL(SINE_fixedTick) & carrier_genomes == genomeCount)
  		{
  			SINE_fixedTick = sim.cycle;
  
  			for (m in all_matches)
  				m.setValue("SINE_fixedTick_" + popname, SINE_fixedTick);
  		}
  
  		if (isNULL(SINE_fixedTick))
  			SINE_fixedTick = -1;
  
  		catn("Generation " + sim.cycle +
  			", SINE_TE_" + popname +
  			", tag " + current_tag +
  			", originTick " + origin +
  			", disabledTick " + disabledTick +
  			", SINE_fixedTick " + SINE_fixedTick +
  			", carrier_frequency " + format("%0.5f", carrier_frequency) +
  			", active_copies " + active_copies +
  			", disabled_copies " + disabled_copies +
  			", active " + format("%0.2f", active_percent) + "%" +
  			", disabled " + format("%0.2f", disabled_percent) + "%");
  	}
  
  }
  
  1:40000 late()
  {
  	if (sim.cycle <= START_TICK)
  		return;
  
  	countTEsInPop(p1, "p1");
  
  	// Heterozygosities
  	H_m1_p1 = calcHeterozygosity_m1(p1);
  	H_m6_p1 = calcHeterozygosity_m6(p1);
  	H_neutral_p1 = calcHeterozygosityNeutral(p1);
  	H_DNA_TE_p1 = calcHeterozygosityDNA_TE(p1);
  	H_RNA_TE_p1 = calcHeterozygosityRNA_TE(p1);
  	H_TE_p1 = calcHeterozygosityTE(p1);
  
  	// Ratios
  	H_active_TE_over_neutral_p1 = H_neutral_p1 > 0.0 ? H_TE_p1 / H_neutral_p1 else 0.0;
  	DNA_TE_over_neutral_p1 = H_neutral_p1 > 0.0 ? H_DNA_TE_p1 / H_neutral_p1 else 0.0;
  	RNA_TE_over_neutral_p1 = H_neutral_p1 > 0.0 ? H_RNA_TE_p1 / H_neutral_p1 else 0.0;
  
  	// Ne estimates based only on neutral classes
  	Ne_NEUTRAL_p1 = H_m1_p1 / (4 * MU);
  	Ne_CONTROL_p1 = H_m6_p1 / (4 * MU);
  	Ne_BOTH_p1 = H_neutral_p1 / (8 * MU);
  
  	print("Generation: " + sim.cycle +
  		", ANCESTOR PHASE" +
  		", Census_p1:" + p1.individualCount +
  		", Ne_NEUTRAL_p1: " + Ne_NEUTRAL_p1 +
  		", Ne_CONTROL_p1: " + Ne_CONTROL_p1 +
  		", Ne_BOTH_p1: " + Ne_BOTH_p1 +
  		", H_DNA_TE_p1: " + H_DNA_TE_p1 +
  		", H_RNA_TE_p1: " + H_RNA_TE_p1 +
  		", H_active_TE_over_neutral_p1: " + H_active_TE_over_neutral_p1);
  
  	file = END_PREFIX + ".tsv";
  
  	if (sim.cycle == START_TICK + 1) {
  		headers = "Generation\tCensus_p1\tH_m1_p1\tH_m6_p1\tH_neutral_p1\tH_DNA_TE_p1\tH_RNA_TE_p1\tH_TE_p1\tNe_NEUTRAL_p1\tNe_CONTROL_p1\tNe_BOTH_p1\tH_active_TE_over_neutral_p1\tDNA_TE_over_neutral_p1\tRNA_TE_over_neutral_p1";
  		if (!writeFile(file, headers + "\n", append=F))
  			stop("Failed to write segment header.");
  	}
  
  	string = paste(
  		sim.cycle,
  		p1.individualCount,
  		H_m1_p1,
  		H_m6_p1,
  		H_neutral_p1,
  		H_DNA_TE_p1,
  		H_RNA_TE_p1,
  		H_TE_p1,
  		Ne_NEUTRAL_p1,
  		Ne_CONTROL_p1,
  		Ne_BOTH_p1,
  		H_active_TE_over_neutral_p1,
  		DNA_TE_over_neutral_p1,
  		RNA_TE_over_neutral_p1,
  
  		sep="\t"
  		);
  
  	if (!writeFile(file, string, append=T))
  		stop("Failed to append to segment TSV.");
  
  	if (sim.cycle == END_TICK)
  	{
  		saveBurnCheckpoint();
  		sim.simulationFinished();
  	}
  }









2) Run the simulation
------------------------

Run the simulation 100 times (100 independent replicates).

.. code-block:: bash

  cd /lustre/scratch/mhoyosro/project1/PAPER
  nano burn_TE_2026.sh

.. code-block:: bash

  #!/bin/bash
  #SBATCH --job-name=burn_TE
  #SBATCH --output=burn_TE_output/logs/burn_TE_%A_%a.out
  #SBATCH --error=burn_TE_output/logs/burn_TE_%A_%a.err
  #SBATCH --partition=nocona
  #SBATCH --nodes=1
  #SBATCH --ntasks=1
  #SBATCH --cpus-per-task=1
  #SBATCH --array=1-100
  #SBATCH --time=24:00:00
  #SBATCH --mem=16G
  
  set -euo pipefail
  
  export PATH="/lustre/work/mhoyosro/software/SLiM-master/build:${PATH}"
  
  BASE=/lustre/scratch/mhoyosro/project1/PAPER
  REP="${SLURM_ARRAY_TASK_ID}"
  SEED=$((410000 + REP))
  
  cd "${BASE}"
  slim -s "${SEED}" -d "rep=${REP}" "${BASE}/burn_TE.slim"


Note: The 24-hour time limit (#SBATCH --time=24:00:00) caused 38 of the 100 replicates to time out before saving a complete checkpoint at generation 10,000. Use a 48-hour limit for the next segment. For this pilot, we will continue only the 62 replicates that saved complete checkpoints.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~






3) Resume the 62 completed replicates from generation 10,000
------------------------------------------------------------

The first Slurm array (job 26665618) ran 100 replicates with a
24-hour time limit. Sixty-two replicates saved complete checkpoints
at generation 10,000. Of the other 38, 36 stopped before generation
10,000. Replicates 86 and 99 recorded generation 10,000 and wrote
a .trees file, but timed out before saving the .state.tsv and .done
files. We excluded all 38 incomplete replicates from the second
segment of this pilot.

3.1) Create the SLiM script for the second segment
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

From the PAPER directory, copy the original SLiM script and edit the
two generation settings in the copy.

.. code-block:: bash

   cd /lustre/scratch/mhoyosro/project1/PAPER
   cp burn_TE.slim burn_TE_10000_20000.slim

   sed -i \
     -e 's/defineConstant("START_TICK", 0);/defineConstant("START_TICK", 10000);/' \
     -e 's/defineConstant("END_TICK", 10000);/defineConstant("END_TICK", 20000);/' \
     burn_TE_10000_20000.slim

   grep -nE 'defineConstant\("(START_TICK|END_TICK)"' \
     burn_TE_10000_20000.slim

The two definitions should read:

.. code-block:: slim

   defineConstant("START_TICK", 10000);
   defineConstant("END_TICK", 20000);

Keep OUT_DIR set to "burn_TE_output". For each replicate, SLiM reads
the checkpoint with the suffix _t10000 from that directory. The
first new generation is 10,001. The new TSV and checkpoint use the
suffix _t20000, so the files from generation 10,000 remain available.

3.2) Create the Slurm submission script
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Save the following as burn_TE_2026-II.sh. The array contains the
62 replicate IDs with complete checkpoints. Each task has a 48-hour
time limit and uses a reproducible seed defined as 510000 plus the
replicate ID.

.. code-block:: bash

   nano burn_TE_2026-II.sh

.. code-block:: bash

   #!/bin/bash
   #SBATCH --job-name=burn_TE
   #SBATCH --output=burn_TE_output/logs/burn_TE_%A_%a.out
   #SBATCH --error=burn_TE_output/logs/burn_TE_%A_%a.err
   #SBATCH --partition=nocona
   #SBATCH --nodes=1
   #SBATCH --ntasks=1
   #SBATCH --cpus-per-task=1
   #SBATCH --array=1-15,22,27-35,40-44,46-47,49-52,57-65,68-72,81-85,87-92,100
   #SBATCH --time=2-00:00:00
   #SBATCH --mem=16G

   set -euo pipefail

   export PATH="/lustre/work/mhoyosro/software/SLiM-master/build:${PATH}"

   BASE=/lustre/scratch/mhoyosro/project1/PAPER
   REP="${SLURM_ARRAY_TASK_ID}"
   SEED=$((510000 + REP))

   cd "${BASE}"
   slim -s "${SEED}" -d "rep=${REP}" "${BASE}/burn_TE_10000_20000.slim"

3.3) Submit the second segment
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Submit from PAPER so the relative log paths resolve correctly.
Create the log directory before submitting the job.

.. code-block:: bash

   cd /lustre/scratch/mhoyosro/project1/PAPER
   mkdir -p burn_TE_output/logs
   sbatch burn_TE_2026-II.sh

The submission returned job ID 26676685. Slurm showed tasks from
that array running and pending.

3.4) Verify the restart and completion
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Check the output and error logs for replicate 1.

.. code-block:: bash

   grep -m 2 -E 'Resumed replicate|Generation: 10001,' \
     burn_TE_output/logs/burn_TE_26676685_1.out

   tail -n 20 burn_TE_output/logs/burn_TE_26676685_1.err

The expected restart message is "Resumed replicate 1 at tick 10000",
followed by the first new generation, "Generation: 10001". At the end
of the segment, verify that the last row of each replicate's _t20000.tsv
is generation 20,000 and that its .trees, .state.tsv, and .done files
exist and are nonempty. At the time of this note, task startup was
observed in Slurm. Checkpoint loading and completion of the segment
were still pending verification.

3.5) Troubleshooting notes from this run
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* Job 26676530 finished in one second with empty logs. The submitted
  shell script ended after the SEED assignment and omitted the command
  that runs SLiM.
* Job 26676604 invoked SLiM, which reported "could not open input file".
  The shell script pointed to burn_TE_10000_20000.slim before that file
  had been created. Copying burn_TE.slim and editing START_TICK and
  END_TICK resolved the missing-file error.
