#include "XSbench_header.h"

////////////////////////////////////////////////////////////////////////////////////
// BASELINE FUNCTIONS
////////////////////////////////////////////////////////////////////////////////////
// All "baseline" code is at the top of this file. The baseline code is a simple
// implementation of the algorithm, with only minor CPU optimizations in place.
// Following these functions are a number of optimized variants,
// which each deploy a different combination of optimizations strategies. By
// default, XSBench will only run the baseline implementation. Optimized variants
// must be specifically selected using the "-k <optimized variant ID>" command
// line argument.
////////////////////////////////////////////////////////////////////////////////////

static inline void calculate_macro_xs_unionized_at(
		double p_energy, int mat, long idx, long n_isotopes, long n_gridpoints,
		const int * restrict num_nucs, const double * restrict concs,
		const int * restrict index_data, const NuclideGridPoint * restrict nuclide_grids,
		const int * restrict mats, double * restrict macro_xs_vector, int max_num_nucs );

unsigned long long run_event_based_simulation(Inputs in, SimulationData SD, int mype)
{
	if( mype == 0)	
		printf("Beginning event based simulation...\n");
	
	////////////////////////////////////////////////////////////////////////////////
	// SUMMARY: Simulation Data Structure Manifest for "SD" Object
	// Here we list all heap arrays (and lengths) in SD that would need to be
	// offloaded manually if using an accelerator with a seperate memory space
	////////////////////////////////////////////////////////////////////////////////
	// int * num_nucs;                     // Length = length_num_nucs;
	// double * concs;                     // Length = length_concs
	// int * mats;                         // Length = length_mats
	// double * unionized_energy_array;    // Length = length_unionized_energy_array
	// int * index_grid;                   // Length = length_index_grid
	// NuclideGridPoint * nuclide_grid;    // Length = length_nuclide_grid
	// 
	// Note: "unionized_energy_array" and "index_grid" can be of zero length
	//        depending on lookup method.
	//
	// Note: "Lengths" are given as the number of objects in the array, not the
	//       number of bytes.
	////////////////////////////////////////////////////////////////////////////////


	////////////////////////////////////////////////////////////////////////////////
	// Begin Actual Simulation Loop 
	////////////////////////////////////////////////////////////////////////////////
	unsigned long long verification = 0;
	const int chunk_size = 100;
	const int n_chunks = (in.lookups + chunk_size - 1) / chunk_size;
	int c = 0;
	#pragma omp parallel for schedule(dynamic,1) reduction(+:verification)
	for( c = 0; c < n_chunks; c++ )
	{
		#ifdef AML
		int * num_nucs = aml_replicaset_hwloc_local_replica(SD.num_nucs_replica);
		double * concs = aml_replicaset_hwloc_local_replica(SD.concs_replica);
		double * unionized_energy_array = aml_replicaset_hwloc_local_replica(SD.unionized_energy_array_replica);
		int * index_grid = aml_replicaset_hwloc_local_replica(SD.index_grid_replica);
		NuclideGridPoint * nuclide_grid = aml_replicaset_hwloc_local_replica(SD.nuclide_grid_replica);
		#else
		int * num_nucs = SD.num_nucs;
		double * concs = SD.concs;
		double * unionized_energy_array = SD.unionized_energy_array;
		int * index_grid = SD.index_grid;
		NuclideGridPoint * nuclide_grid = SD.nuclide_grid;
		#endif

		int start_i = c * chunk_size;
		int end_i = start_i + chunk_size;
		if( end_i > in.lookups )
			end_i = in.lookups;

		// Fast-forward once per 100-lookup chunk; each lookup advances the LCG by 2 draws.
		uint64_t seed = fast_forward_LCG(STARTING_SEED, 2ULL * (uint64_t)start_i);
		int i = start_i;

		if( in.grid_type == UNIONIZED )
		{
			const long ueg_n = in.n_isotopes * in.n_gridpoints;
			for( ; i + 7 < end_i; i += 8 )
			{
				double es[8];
				int ms[8];
				for( int q = 0; q < 8; q++ )
				{
					es[q] = LCG_random_double(&seed);
					ms[q] = pick_mat(&seed);
				}

				// Run 8 independent unionized-grid binary searches in lockstep
				// to overlap cache/memory latency across independent events.
				long b0 = 0, b1 = 0, b2 = 0, b3 = 0;
				long b4 = 0, b5 = 0, b6 = 0, b7 = 0;
				long len = ueg_n - 1;
				while( len > 1 )
				{
					long half = len >> 1;
					long p0 = b0 + half, p1 = b1 + half, p2 = b2 + half, p3 = b3 + half;
					long p4 = b4 + half, p5 = b5 + half, p6 = b6 + half, p7 = b7 + half;
					b0 = (unionized_energy_array[p0] > es[0]) ? b0 : p0;
					b1 = (unionized_energy_array[p1] > es[1]) ? b1 : p1;
					b2 = (unionized_energy_array[p2] > es[2]) ? b2 : p2;
					b3 = (unionized_energy_array[p3] > es[3]) ? b3 : p3;
					b4 = (unionized_energy_array[p4] > es[4]) ? b4 : p4;
					b5 = (unionized_energy_array[p5] > es[5]) ? b5 : p5;
					b6 = (unionized_energy_array[p6] > es[6]) ? b6 : p6;
					b7 = (unionized_energy_array[p7] > es[7]) ? b7 : p7;
					len -= half;
				}

				const long idxs[8] = { b0, b1, b2, b3, b4, b5, b6, b7 };

#if defined(__GNUC__) || defined(__clang__)
				for( int q = 0; q < 8; q++ )
				{
					if( num_nucs[ms[q]] > 0 )
					{
						int first_nuc = SD.mats[(long)ms[q] * SD.max_num_nucs];
						__builtin_prefetch(&index_grid[idxs[q] * in.n_isotopes + first_nuc], 0, 3);
					}
				}
#endif

				for( int q = 0; q < 8; q++ )
				{
					double macro_xs_vector[5];
					calculate_macro_xs_unionized_at(
							es[q], ms[q], idxs[q], in.n_isotopes, in.n_gridpoints,
							num_nucs, concs, index_grid, nuclide_grid, SD.mats,
							macro_xs_vector, SD.max_num_nucs );

					double max = -1.0;
					int max_idx = 0;
					for( int j = 0; j < 5; j++ )
					{
						if( macro_xs_vector[j] > max )
						{
							max = macro_xs_vector[j];
							max_idx = j;
						}
					}
					verification += max_idx + 1;
				}
			}
		}

		for( ; i < end_i; i++ )
		{
			// Randomly pick an energy and material for the particle
			double p_energy = LCG_random_double(&seed);
			int mat         = pick_mat(&seed);

			double macro_xs_vector[5] = {0};

			// Perform macroscopic Cross Section Lookup
			calculate_macro_xs(
					p_energy,        // Sampled neutron energy (in lethargy)
					mat,             // Sampled material type index neutron is in
					in.n_isotopes,   // Total number of isotopes in simulation
					in.n_gridpoints, // Number of gridpoints per isotope in simulation
					num_nucs,     // 1-D array with number of nuclides per material
					concs,        // Flattened 2-D array with concentration of each nuclide in each material
					unionized_energy_array, // 1-D Unionized energy array
					index_grid,   // Flattened 2-D grid holding indices into nuclide grid for each unionized energy level
					nuclide_grid, // Flattened 2-D grid holding energy levels and XS_data for all nuclides in simulation
					SD.mats,         // Flattened 2-D array with nuclide indices defining composition of each type of material
					macro_xs_vector, // 1-D array with result of the macroscopic cross section (5 different reaction channels)
					in.grid_type,    // Lookup type (nuclide, hash, or unionized)
					in.hash_bins,    // Number of hash bins used (if using hash lookup type)
					SD.max_num_nucs  // Maximum number of nuclides present in any material
					);

			// For verification, and to prevent the compiler from optimizing
			// all work out, we interrogate the returned macro_xs_vector array
			// to find its maximum value index, then increment the verification
			// value by that index. In this implementation, we prevent thread
			// contention by using an OMP reduction on the verification value.
			// For accelerators, a different approach might be required
			// (e.g., atomics, reduction of thread-specific values in large
			// array via CUDA thrust, etc).
			double max = -1.0;
			int max_idx = 0;
			for(int j = 0; j < 5; j++ )
			{
				if( macro_xs_vector[j] > max )
				{
					max = macro_xs_vector[j];
					max_idx = j;
				}
			}
			verification += max_idx+1;
		}
	}

	return verification;
}

unsigned long long run_history_based_simulation(Inputs in, SimulationData SD, int mype)
{
	if( mype == 0)	
		printf("Beginning history based simulation...\n");

	
	////////////////////////////////////////////////////////////////////////////////
	// SUMMARY: Simulation Data Structure Manifest for "SD" Object
	// Here we list all heap arrays (and lengths) in SD that would need to be
	// offloaded manually if using an accelerator with a seperate memory space
	////////////////////////////////////////////////////////////////////////////////
	// int * num_nucs;                     // Length = length_num_nucs;
	// double * concs;                     // Length = length_concs
	// int * mats;                         // Length = length_mats
	// double * unionized_energy_array;    // Length = length_unionized_energy_array
	// int * index_grid;                   // Length = length_index_grid
	// NuclideGridPoint * nuclide_grid;    // Length = length_nuclide_grid
	// 
	// Note: "unionized_energy_array" and "index_grid" can be of zero length
	//        depending on lookup method.
	//
	// Note: "Lengths" are given as the number of objects in the array, not the
	//       number of bytes.
	////////////////////////////////////////////////////////////////////////////////

	unsigned long long verification = 0;

	// Begin outer lookup loop over particles. This loop is independent.
	int p = 0;
	#pragma omp parallel for schedule(dynamic, 100) reduction(+:verification)
	for( p = 0; p < in.particles; p++ )
	{
		#ifdef AML
		int * num_nucs = aml_replicaset_hwloc_local_replica(SD.num_nucs_replica);
		double * concs = aml_replicaset_hwloc_local_replica(SD.concs_replica);
		double * unionized_energy_array = aml_replicaset_hwloc_local_replica(SD.unionized_energy_array_replica);
		int * index_grid = aml_replicaset_hwloc_local_replica(SD.index_grid_replica);
		NuclideGridPoint * nuclide_grid = aml_replicaset_hwloc_local_replica(SD.nuclide_grid_replica);
		#else
		int * num_nucs = SD.num_nucs;
		double * concs = SD.concs;
		double * unionized_energy_array = SD.unionized_energy_array;
		int * index_grid = SD.index_grid;
		NuclideGridPoint * nuclide_grid = SD.nuclide_grid;
		#endif

		// Set the initial seed value
		uint64_t seed = STARTING_SEED;	

		// Forward seed to lookup index (we need 2 samples per lookup, and
		// we may fast forward up to 5 times after each lookup)
		seed = fast_forward_LCG(seed, p*in.lookups*2*5);

		// Randomly pick an energy and material for the particle
		double p_energy = LCG_random_double(&seed);
		int mat         = pick_mat(&seed); 

		// Inner XS Lookup Loop
		// This loop is dependent!
		// i.e., Next iteration uses data computed in previous iter.
		for( int i = 0; i < in.lookups; i++ )
		{
			double macro_xs_vector[5] = {0};

			// Perform macroscopic Cross Section Lookup
			calculate_macro_xs(
					p_energy,        // Sampled neutron energy (in lethargy)
					mat,             // Sampled material type neutron is in
					in.n_isotopes,   // Total number of isotopes in simulation
					in.n_gridpoints, // Number of gridpoints per isotope in simulation
					num_nucs,     // 1-D array with number of nuclides per material
					concs,        // Flattened 2-D array with concentration of each nuclide in each material
					unionized_energy_array, // 1-D Unionized energy array
					index_grid,   // Flattened 2-D grid holding indices into nuclide grid for each unionized energy level
					nuclide_grid, // Flattened 2-D grid holding energy levels and XS_data for all nuclides in simulation
					SD.mats,         // Flattened 2-D array with nuclide indices for each type of material
					macro_xs_vector, // 1-D array with result of the macroscopic cross section (5 different reaction channels)
					in.grid_type,    // Lookup type (nuclide, hash, or unionized)
					in.hash_bins,    // Number of hash bins used (if using hash lookups)
					SD.max_num_nucs  // Maximum number of nuclides present in any material
					);

		
			// For verification, and to prevent the compiler from optimizing
			// all work out, we interrogate the returned macro_xs_vector array
			// to find its maximum value index, then increment the verification
			// value by that index. In this implementation, we prevent thread
			// contention by using an OMP reduction on it. For other accelerators,
			// a different approach might be required (e.g., atomics, reduction
			// of thread-specific values in large array via CUDA thrust, etc)
			double max = -1.0;
			int max_idx = 0;
			for(int j = 0; j < 5; j++ )
			{
				if( macro_xs_vector[j] > max )
				{
					max = macro_xs_vector[j];
					max_idx = j;
				}
			}
			verification += max_idx+1;

			// Randomly pick next energy and material for the particle
			// Also incorporates results from macro_xs lookup to
			// enforce loop dependency.
			// In a real MC app, this dependency is expressed in terms
			// of branching physics sampling, whereas here we are just
			// artificially enforcing this dependence based on fast
			// forwarding the LCG state
			uint64_t n_forward = 0;
			for( int j = 0; j < 5; j++ )
				if( macro_xs_vector[j] > 1.0 )
					n_forward++;
			if( n_forward > 0 )
				seed = fast_forward_LCG(seed, n_forward);

			p_energy = LCG_random_double(&seed);
			mat      = pick_mat(&seed); 
		}

	}
	return verification;
}

static inline void interpolate_micro_xs( double p_energy,
                                         const NuclideGridPoint * restrict low,
                                         double * restrict xs_vector )
{
	const NuclideGridPoint * restrict high = low + 1;

	// calculate the re-useable interpolation factor
	double f = (high->energy - p_energy) / (high->energy - low->energy);

	// Total XS
	xs_vector[0] = high->total_xs - f * (high->total_xs - low->total_xs);

	// Elastic XS
	xs_vector[1] = high->elastic_xs - f * (high->elastic_xs - low->elastic_xs);

	// Absorbtion XS
	xs_vector[2] = high->absorbtion_xs - f * (high->absorbtion_xs - low->absorbtion_xs);

	// Fission XS
	xs_vector[3] = high->fission_xs - f * (high->fission_xs - low->fission_xs);

	// Nu Fission XS
	xs_vector[4] = high->nu_fission_xs - f * (high->nu_fission_xs - low->nu_fission_xs);
}

static inline void calculate_macro_xs_unionized_at(
		double p_energy, int mat, long idx, long n_isotopes, long n_gridpoints,
		const int * restrict num_nucs, const double * restrict concs,
		const int * restrict index_data, const NuclideGridPoint * restrict nuclide_grids,
		const int * restrict mats, double * restrict macro_xs_vector, int max_num_nucs )
{
	const int n_nucs = num_nucs[mat];
	const int * restrict mat_nucs = &mats[(long)mat * max_num_nucs];
	const double * restrict mat_concs = &concs[(long)mat * max_num_nucs];
	const int * restrict idx_row = &index_data[idx * n_isotopes];

	double m0 = 0.0, m1 = 0.0, m2 = 0.0, m3 = 0.0, m4 = 0.0;
	const int pf_dist = 12;
	int pf_init = (n_nucs < pf_dist) ? n_nucs : pf_dist;

	// Sliding-window software prefetch over nuclide grid entries to overlap
	// independent cache misses while preserving exact accumulation order.
	for( int j = 0; j < pf_init; j++ )
	{
		int p_nuc = mat_nucs[j];
		long lower = idx_row[p_nuc];
		lower -= ( lower == n_gridpoints - 1 );
		const NuclideGridPoint * pf_low = &nuclide_grids[(long)p_nuc * n_gridpoints + lower];
#if defined(__GNUC__) || defined(__clang__)
		__builtin_prefetch( pf_low, 0, 3 );
		__builtin_prefetch( (const char *)pf_low + 64, 0, 3 );
#endif
	}

	int main_end = n_nucs - pf_dist;
	for( int j = 0; j < main_end; j++ )
	{
		int pf_nuc = mat_nucs[j + pf_dist];
		long pf_lower = idx_row[pf_nuc];
		pf_lower -= ( pf_lower == n_gridpoints - 1 );
		const NuclideGridPoint * pf_low = &nuclide_grids[(long)pf_nuc * n_gridpoints + pf_lower];
#if defined(__GNUC__) || defined(__clang__)
		__builtin_prefetch( pf_low, 0, 3 );
		__builtin_prefetch( (const char *)pf_low + 64, 0, 3 );
#endif
		int p_nuc = mat_nucs[j];
		long lower = idx_row[p_nuc];
		lower -= ( lower == n_gridpoints - 1 );
		const NuclideGridPoint * low = &nuclide_grids[(long)p_nuc * n_gridpoints + lower];
		double xs_vector[5];
		double conc = mat_concs[j];
		interpolate_micro_xs( p_energy, low, xs_vector );
		m0 += xs_vector[0] * conc;
		m1 += xs_vector[1] * conc;
		m2 += xs_vector[2] * conc;
		m3 += xs_vector[3] * conc;
		m4 += xs_vector[4] * conc;
	}

	for( int j = (main_end > 0) ? main_end : 0; j < n_nucs; j++ )
	{
		int p_nuc = mat_nucs[j];
		long lower = idx_row[p_nuc];
		lower -= ( lower == n_gridpoints - 1 );
		const NuclideGridPoint * low = &nuclide_grids[(long)p_nuc * n_gridpoints + lower];
		double xs_vector[5];
		double conc = mat_concs[j];
		interpolate_micro_xs( p_energy, low, xs_vector );
		m0 += xs_vector[0] * conc;
		m1 += xs_vector[1] * conc;
		m2 += xs_vector[2] * conc;
		m3 += xs_vector[3] * conc;
		m4 += xs_vector[4] * conc;
	}

	macro_xs_vector[0] = m0;
	macro_xs_vector[1] = m1;
	macro_xs_vector[2] = m2;
	macro_xs_vector[3] = m3;
	macro_xs_vector[4] = m4;
}

// Calculates the microscopic cross section for a given nuclide & energy
void calculate_micro_xs(   double p_energy, int nuc, long n_isotopes,
                           long n_gridpoints,
                           double * restrict egrid, int * restrict index_data,
                           NuclideGridPoint * restrict nuclide_grids,
                           long idx, double * restrict xs_vector, int grid_type, int hash_bins ){
	(void)egrid;
	const NuclideGridPoint * restrict nuc_grid = &nuclide_grids[(long)nuc * n_gridpoints];
	const NuclideGridPoint * restrict low;

	// If using only the nuclide grid, we must perform a binary search
	// to find the energy location in this particular nuclide's grid.
	if( grid_type == NUCLIDE )
	{
		// Perform binary search on the Nuclide Grid to find the index
		idx = grid_search_nuclide( n_gridpoints, p_energy, (NuclideGridPoint *)nuc_grid, 0, n_gridpoints-1);

		// pull ptr from nuclide grid and check to ensure that
		// we're not reading off the end of the nuclide's grid
		idx -= ( idx == n_gridpoints - 1 );
		low = &nuc_grid[idx];
	}
	else if( grid_type == UNIONIZED) // Unionized Energy Grid - we already know the index, no binary search needed.
	{
		// pull ptr from energy grid and check to ensure that
		// we're not reading off the end of the nuclide's grid
		long lower = index_data[idx * n_isotopes + nuc];
		lower -= ( lower == n_gridpoints - 1 );
		low = &nuc_grid[lower];
	}
	else // Hash grid
	{
		// load lower bounding index
		int u_low = index_data[idx * n_isotopes + nuc];

		// Determine higher bounding index
		int u_high;
		if( idx == hash_bins - 1 )
			u_high = n_gridpoints - 1;
		else
			u_high = index_data[(idx+1)*n_isotopes + nuc] + 1;

		// Check edge cases to make sure energy is actually between these
		// Then, if things look good, search for gridpoint in the nuclide grid
		// within the lower and higher limits we've calculated.
		double e_low  = nuc_grid[u_low].energy;
		double e_high = nuc_grid[u_high].energy;
		long lower;
		if( p_energy <= e_low )
			lower = 0;
		else if( p_energy >= e_high )
			lower = n_gridpoints - 1;
		else
			lower = grid_search_nuclide( n_gridpoints, p_energy, (NuclideGridPoint *)nuc_grid, u_low, u_high);

		lower -= ( lower == n_gridpoints - 1 );
		low = &nuc_grid[lower];
	}

	interpolate_micro_xs( p_energy, low, xs_vector );
}

// Calculates macroscopic cross section based on a given material & energy 
void calculate_macro_xs( double p_energy, int mat, long n_isotopes,
                         long n_gridpoints, int * restrict num_nucs,
                         double * restrict concs,
                         double * restrict egrid, int * restrict index_data,
                         NuclideGridPoint * restrict nuclide_grids,
                         int * restrict mats,
                         double * restrict macro_xs_vector, int grid_type, int hash_bins, int max_num_nucs ){
	const int n_nucs = num_nucs[mat];
	const int * restrict mat_nucs = &mats[(long)mat * max_num_nucs];
	const double * restrict mat_concs = &concs[(long)mat * max_num_nucs];

	if( grid_type == UNIONIZED )
	{
		long idx = grid_search( n_isotopes * n_gridpoints, p_energy, egrid );
		calculate_macro_xs_unionized_at(
				p_energy, mat, idx, n_isotopes, n_gridpoints,
				num_nucs, concs, index_data, nuclide_grids, mats,
				macro_xs_vector, max_num_nucs );
		return;
	}

	double m0 = 0.0, m1 = 0.0, m2 = 0.0, m3 = 0.0, m4 = 0.0;

	if( grid_type == NUCLIDE )
	{
		// Run independent branchless nuclide binary searches in lockstep
		// (8-wide, then 4-wide) to overlap cache/memory latency while
		// accumulating macroscopic cross sections in exact nuclide order.
		int j = 0;
		if( n_gridpoints >= 2 )
		{
			for( ; j + 7 < n_nucs; j += 8 )
			{
				const NuclideGridPoint * b0 = &nuclide_grids[(long)mat_nucs[j]     * n_gridpoints];
				const NuclideGridPoint * b1 = &nuclide_grids[(long)mat_nucs[j + 1] * n_gridpoints];
				const NuclideGridPoint * b2 = &nuclide_grids[(long)mat_nucs[j + 2] * n_gridpoints];
				const NuclideGridPoint * b3 = &nuclide_grids[(long)mat_nucs[j + 3] * n_gridpoints];
				const NuclideGridPoint * b4 = &nuclide_grids[(long)mat_nucs[j + 4] * n_gridpoints];
				const NuclideGridPoint * b5 = &nuclide_grids[(long)mat_nucs[j + 5] * n_gridpoints];
				const NuclideGridPoint * b6 = &nuclide_grids[(long)mat_nucs[j + 6] * n_gridpoints];
				const NuclideGridPoint * b7 = &nuclide_grids[(long)mat_nucs[j + 7] * n_gridpoints];
				long len = n_gridpoints - 1;

				while( len > 1 )
				{
					long half = len >> 1;
					const NuclideGridPoint * p0 = b0 + half;
					const NuclideGridPoint * p1 = b1 + half;
					const NuclideGridPoint * p2 = b2 + half;
					const NuclideGridPoint * p3 = b3 + half;
					const NuclideGridPoint * p4 = b4 + half;
					const NuclideGridPoint * p5 = b5 + half;
					const NuclideGridPoint * p6 = b6 + half;
					const NuclideGridPoint * p7 = b7 + half;
					b0 = (p0->energy > p_energy) ? b0 : p0;
					b1 = (p1->energy > p_energy) ? b1 : p1;
					b2 = (p2->energy > p_energy) ? b2 : p2;
					b3 = (p3->energy > p_energy) ? b3 : p3;
					b4 = (p4->energy > p_energy) ? b4 : p4;
					b5 = (p5->energy > p_energy) ? b5 : p5;
					b6 = (p6->energy > p_energy) ? b6 : p6;
					b7 = (p7->energy > p_energy) ? b7 : p7;
					len -= half;
				}

				const NuclideGridPoint * lows[8] = { b0, b1, b2, b3, b4, b5, b6, b7 };
				for( int b = 0; b < 8; b++ )
				{
					double xs_vector[5];
					double conc = mat_concs[j + b];
					interpolate_micro_xs( p_energy, lows[b], xs_vector );
					m0 += xs_vector[0] * conc;
					m1 += xs_vector[1] * conc;
					m2 += xs_vector[2] * conc;
					m3 += xs_vector[3] * conc;
					m4 += xs_vector[4] * conc;
				}
			}

			for( ; j + 3 < n_nucs; j += 4 )
			{
				const NuclideGridPoint * b0 = &nuclide_grids[(long)mat_nucs[j]     * n_gridpoints];
				const NuclideGridPoint * b1 = &nuclide_grids[(long)mat_nucs[j + 1] * n_gridpoints];
				const NuclideGridPoint * b2 = &nuclide_grids[(long)mat_nucs[j + 2] * n_gridpoints];
				const NuclideGridPoint * b3 = &nuclide_grids[(long)mat_nucs[j + 3] * n_gridpoints];
				long len = n_gridpoints - 1;

				while( len > 1 )
				{
					long half = len >> 1;
					const NuclideGridPoint * p0 = b0 + half;
					const NuclideGridPoint * p1 = b1 + half;
					const NuclideGridPoint * p2 = b2 + half;
					const NuclideGridPoint * p3 = b3 + half;
					b0 = (p0->energy > p_energy) ? b0 : p0;
					b1 = (p1->energy > p_energy) ? b1 : p1;
					b2 = (p2->energy > p_energy) ? b2 : p2;
					b3 = (p3->energy > p_energy) ? b3 : p3;
					len -= half;
				}

				const NuclideGridPoint * lows[4] = { b0, b1, b2, b3 };
				for( int b = 0; b < 4; b++ )
				{
					double xs_vector[5];
					double conc = mat_concs[j + b];
					interpolate_micro_xs( p_energy, lows[b], xs_vector );
					m0 += xs_vector[0] * conc;
					m1 += xs_vector[1] * conc;
					m2 += xs_vector[2] * conc;
					m3 += xs_vector[3] * conc;
					m4 += xs_vector[4] * conc;
				}
			}
		}

		for( ; j < n_nucs; j++ )
		{
			double xs_vector[5];
			const NuclideGridPoint * nuc_grid = &nuclide_grids[(long)mat_nucs[j] * n_gridpoints];
			long lower = grid_search_nuclide( n_gridpoints, p_energy, (NuclideGridPoint *)nuc_grid, 0, n_gridpoints - 1 );
			lower -= ( lower == n_gridpoints - 1 );
			interpolate_micro_xs( p_energy, &nuc_grid[lower], xs_vector );
			double conc = mat_concs[j];
			m0 += xs_vector[0] * conc;
			m1 += xs_vector[1] * conc;
			m2 += xs_vector[2] * conc;
			m3 += xs_vector[3] * conc;
			m4 += xs_vector[4] * conc;
		}
	}
	else // HASH
	{
		double du = 1.0 / hash_bins;
		long idx = p_energy / du;
		const int * restrict idx_row = &index_data[idx * n_isotopes];
		const int * restrict idx_next_row = (idx == hash_bins - 1) ? NULL : &index_data[(idx + 1) * n_isotopes];

		const int pf_dist = 12;
		int pf_init = (n_nucs < pf_dist) ? n_nucs : pf_dist;
		for( int j = 0; j < pf_init; j++ )
		{
			int p_nuc = mat_nucs[j];
			long u_low = idx_row[p_nuc];
			u_low -= ( u_low == n_gridpoints - 1 );
			const NuclideGridPoint * pf_low = &nuclide_grids[(long)p_nuc * n_gridpoints + u_low];
#if defined(__GNUC__) || defined(__clang__)
			__builtin_prefetch( pf_low, 0, 3 );
			__builtin_prefetch( (const char *)pf_low + 64, 0, 3 );
#endif
		}

		for( int j = 0; j < n_nucs; j++ )
		{
			if( j + pf_dist < n_nucs )
			{
				int pf_nuc = mat_nucs[j + pf_dist];
				long pf_u_low = idx_row[pf_nuc];
				pf_u_low -= ( pf_u_low == n_gridpoints - 1 );
				const NuclideGridPoint * pf_low = &nuclide_grids[(long)pf_nuc * n_gridpoints + pf_u_low];
#if defined(__GNUC__) || defined(__clang__)
				__builtin_prefetch( pf_low, 0, 3 );
				__builtin_prefetch( (const char *)pf_low + 64, 0, 3 );
#endif
			}

			double xs_vector[5];
			int p_nuc = mat_nucs[j];
			const NuclideGridPoint * nuc_grid = &nuclide_grids[(long)p_nuc * n_gridpoints];
			int u_low = idx_row[p_nuc];
			int u_high = (idx_next_row == NULL) ? (int)(n_gridpoints - 1) : (idx_next_row[p_nuc] + 1);
			double e_low  = nuc_grid[u_low].energy;
			double e_high = nuc_grid[u_high].energy;
			long lower;
			if( p_energy <= e_low )
				lower = 0;
			else if( p_energy >= e_high )
				lower = n_gridpoints - 1;
			else
			{
				// Unroll two branchless binary-search steps to handle the common
				// hash bin width (u_high - u_low <= 4) without loop-exit mispredicts.
				lower = u_low;
				long len = u_high - u_low;
				{
					long half = len >> 1;
					long mid = lower + half;
					lower = (nuc_grid[mid].energy > p_energy) ? lower : mid;
					len -= half;
				}
				{
					long half = len >> 1;
					long mid = lower + half;
					lower = (nuc_grid[mid].energy > p_energy) ? lower : mid;
					len -= half;
				}
				while( len > 1 )
				{
					long half = len >> 1;
					long mid = lower + half;
					lower = (nuc_grid[mid].energy > p_energy) ? lower : mid;
					len -= half;
				}
			}
			lower -= ( lower == n_gridpoints - 1 );
			interpolate_micro_xs( p_energy, &nuc_grid[lower], xs_vector );
			double conc = mat_concs[j];
			m0 += xs_vector[0] * conc;
			m1 += xs_vector[1] * conc;
			m2 += xs_vector[2] * conc;
			m3 += xs_vector[3] * conc;
			m4 += xs_vector[4] * conc;
		}
	}

	macro_xs_vector[0] = m0;
	macro_xs_vector[1] = m1;
	macro_xs_vector[2] = m2;
	macro_xs_vector[3] = m3;
	macro_xs_vector[4] = m4;
}


// binary search for energy on unionized energy grid
// returns lower index
long grid_search( long n, double quarry, double * restrict A)
{
	long base = 0;
	long len = n - 1;

	while( len > 1 )
	{
		long half = len >> 1;
		long mid = base + half;
#if defined(__GNUC__) || defined(__clang__)
		if( len > 16 )
		{
			long next_half = (len - half) >> 1;
			__builtin_prefetch( &A[base + next_half], 0, 3 );
			__builtin_prefetch( &A[mid + next_half], 0, 3 );
		}
#endif
		base = ( A[mid] > quarry ) ? base : mid;
		len -= half;
	}

	return base;
}

// binary search for energy on nuclide energy grid
long grid_search_nuclide( long n, double quarry, NuclideGridPoint * A, long low, long high)
{
	(void)n;
	long base = low;
	long len = high - low;

	while( len > 1 )
	{
		long half = len >> 1;
		long mid = base + half;
		base = ( A[mid].energy > quarry ) ? base : mid;
		len -= half;
	}

	return base;
}

// picks a material based on a probabilistic distribution
int pick_mat( uint64_t * seed )
{
	// Precomputed CDF matching the exact j = i..1 reverse summation order
	// of the 12 core material volume fractions (dist[1..11], with dist[0]
	// selected on fallthrough when roll >= cdf[10]).
	static const double cdf[11] = {
		0x1.a9fbe76c8b439p-5, // i=1:  0.052
		0x1.4ed916872b021p-2, // i=2:  0.275 + 0.052
		0x1.d810624dd2f1bp-2, // i=3:  0.134 + ...
		0x1.3ae147ae147afp-1, // i=4:  0.154 + ...
		0x1.5ba5e353f7ceep-1, // i=5:  0.064 + ...
		0x1.7d70a3d70a3d8p-1, // i=6:  0.066 + ...
		0x1.999999999999ap-1, // i=7:  0.055 + ...
		0x1.9db22d0e56042p-1, // i=8:  0.008 + ...
		0x1.a5604189374bdp-1, // i=9:  0.015 + ...
		0x1.b22d0e560418ap-1, // i=10: 0.025 + ...
		0x1.b8d4fdf3b645bp-1  // i=11: 0.013 + ...
	};
	static const int mat_lut[12] = { 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 0 };

	double roll = LCG_random_double(seed);

	int idx = 0;
	for( int i = 0; i < 11; i++ )
		idx += !(roll < cdf[i]);

	return mat_lut[idx];
}

double LCG_random_double(uint64_t * seed)
{
	// LCG parameters
	const uint64_t m = 9223372036854775808ULL; // 2^63
	const uint64_t a = 2806196910506780709ULL;
	const uint64_t c = 1ULL;
	*seed = (a * (*seed) + c) & (m - 1);
	return (double) (*seed) / (double) m;
}	

uint64_t fast_forward_LCG(uint64_t seed, uint64_t n)
{
	// LCG parameters
	const uint64_t m = 9223372036854775808ULL; // 2^63
	static const uint64_t a_small[6] = {
		1ULL,
		2806196910506780709ULL,
		4118111548459160921ULL,
		169525112420990429ULL,
		6263099103742179569ULL,
		5768464467830792917ULL
	};
	static const uint64_t c_small[6] = {
		0ULL,
		1ULL,
		2806196910506780710ULL,
		6924308458965941631ULL,
		7093833571386932060ULL,
		4133560638274335821ULL
	};

	n &= (m - 1);
	if( n < 6 )
		return (a_small[n] * seed + c_small[n]) & (m - 1);

	uint64_t a = 2806196910506780709ULL;
	uint64_t c = 1ULL;
	uint64_t a_new = 1;
	uint64_t c_new = 0;

	while(n > 0) 
	{
		if(n & 1)
		{
			a_new *= a;
			c_new = c_new * a + c;
		}
		c *= (a + 1);
		a *= a;

		n >>= 1;
	}

	return (a_new * seed + c_new) & (m - 1);
}

////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////
// OPTIMIZED VARIANT FUNCTIONS
////////////////////////////////////////////////////////////////////////////////////
// This section contains a number of optimized variants of some of the above
// functions, which each deploy a different combination of optimizations strategies.
// By default, XSBench will not run any of these variants. They
// must be specifically selected using the "-k <optimized variant ID>" command
// line argument.
//
// As fast parallel sorting will be required for these optimizations, we will
// first define a set of key-value parallel quicksort routines.
////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////


////////////////////////////////////////////////////////////////////////////////////
// Parallel Quicksort Key-Value Sorting Algorithms
////////////////////////////////////////////////////////////////////////////////////
//
// These algorithms are based on the parallel quicksort implementation by
// Eduard Lopez published at https://github.com/eduardlopez/quicksort-parallel
//
// Eduard's original version was for an integer type quicksort, but I have modified
// it to form two different versions that can sort key-value pairs together without
// having to bundle them into a separate object. Additionally, I have modified the
// optimal chunk sizes and restricted the number of threads for the array sizing
// that XSBench will be using by default.
//
// Eduard's original implementation carries the following license, which applies to
// the following functions only:
//
//	void quickSort_parallel_internal_i_d(int* key,double * value, int left, int right, int cutoff) 
//  void quickSort_parallel_i_d(int* key,double * value, int lenArray, int numThreads)
//  void quickSort_parallel_internal_d_i(double* key,int * value, int left, int right, int cutoff)
//  void quickSort_parallel_d_i(double* key,int * value, int lenArray, int numThreads)
//
// The MIT License (MIT)
//
// Copyright (c) 2016 Eduard López
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in all
// copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
// SOFTWARE.
//
////////////////////////////////////////////////////////////////////////////////////
void quickSort_parallel_internal_i_d(int* key,double * value, int left, int right, int cutoff) 
{
	int i = left, j = right;
	int tmp;
	int pivot = key[(left + right) / 2];
	
	{
		while (i <= j) {
			while (key[i] < pivot)
				i++;
			while (key[j] > pivot)
				j--;
			if (i <= j) {
				tmp = key[i];
				key[i] = key[j];
				key[j] = tmp;
				double tmp_v = value[i];
				value[i] = value[j];
				value[j] = tmp_v;
				i++;
				j--;
			}
		}

	}

	if ( ((right-left)<cutoff) ){
		if (left < j){ quickSort_parallel_internal_i_d(key, value, left, j, cutoff); }			
		if (i < right){ quickSort_parallel_internal_i_d(key, value, i, right, cutoff); }

	}else{
		#pragma omp task 	
		{ quickSort_parallel_internal_i_d(key, value, left, j, cutoff); }
		#pragma omp task 	
		{ quickSort_parallel_internal_i_d(key, value, i, right, cutoff); }		
	}

}

void quickSort_parallel_i_d(int* key,double * value, int lenArray, int numThreads){

	// Set minumum problem size to still spawn threads for
	int cutoff = 10000;

	// For this problem size, more than 16 threads on CPU is not helpful
	if( numThreads > 16 )
		numThreads = 16;

	#pragma omp parallel num_threads(numThreads)
	{	
		#pragma omp single nowait
		{
			quickSort_parallel_internal_i_d(key,value, 0, lenArray-1, cutoff);	
		}
	}	

}

void quickSort_parallel_internal_d_i(double* key,int * value, int left, int right, int cutoff) 
{
	int i = left, j = right;
	double tmp;
	double pivot = key[(left + right) / 2];
	
	{
		while (i <= j) {
			while (key[i] < pivot)
				i++;
			while (key[j] > pivot)
				j--;
			if (i <= j) {
				tmp = key[i];
				key[i] = key[j];
				key[j] = tmp;
				int tmp_v = value[i];
				value[i] = value[j];
				value[j] = tmp_v;
				i++;
				j--;
			}
		}

	}

	if ( ((right-left)<cutoff) ){
		if (left < j){ quickSort_parallel_internal_d_i(key, value, left, j, cutoff); }			
		if (i < right){ quickSort_parallel_internal_d_i(key, value, i, right, cutoff); }

	}else{
		#pragma omp task 	
		{ quickSort_parallel_internal_d_i(key, value, left, j, cutoff); }
		#pragma omp task 	
		{ quickSort_parallel_internal_d_i(key, value, i, right, cutoff); }		
	}

}

void quickSort_parallel_d_i(double* key,int * value, int lenArray, int numThreads){

	// Set minumum problem size to still spawn threads for
	int cutoff = 10000;

	// For this problem size, more than 16 threads on CPU is not helpful
	if( numThreads > 16 )
		numThreads = 16;

	#pragma omp parallel num_threads(numThreads)
	{	
		#pragma omp single nowait
		{
			quickSort_parallel_internal_d_i(key,value, 0, lenArray-1, cutoff);	
		}
	}	

}

////////////////////////////////////////////////////////////////////////////////////
// Optimization 1 -- Event-based Sample/XS Lookup kernel splitting + Sorting
//                   lookups by material and energy
////////////////////////////////////////////////////////////////////////////////////
// This kernel separates out the sampling and lookup regions of the event-based
// model, and then sorts the lookups by material type and energy. The goal of this
// optimization is to allow for greatly improved cache locality, and XS indices
// loaded from memory may be re-used for multiple lookups.
//
// As efficienct sorting is key for performance, we also must implement an
// efficient key-value parallel sorting algorithm. We also experimented with using
// the C++ version of thrust for these purposes, but found that our own implemtation
// was slightly faster than the thrust library version, so for speed and
// simplicity we will do not add the thrust dependency.
////////////////////////////////////////////////////////////////////////////////////


unsigned long long run_event_based_simulation_optimization_1(Inputs in, SimulationData SD, int mype)
{
	char * optimization_name = "Optimization 1 - Kernel splitting + full material & energy sort";
	
	if( mype == 0)	printf("Simulation Kernel:\"%s\"\n", optimization_name);
	
	////////////////////////////////////////////////////////////////////////////////
	// Allocate Additional Data Structures Needed by Optimized Kernel
	////////////////////////////////////////////////////////////////////////////////
	if( mype == 0)	printf("Allocating additional data required by optimized kernel...\n");
	size_t sz;
	size_t total_sz = 0;
	double start, stop;
	
	// loop variables
	int i = 0;
	int m = 0;

	sz = in.lookups * sizeof(double);
	SD.p_energy_samples = (double *) malloc(sz);
	total_sz += sz;
	SD.length_p_energy_samples = in.lookups;

	sz = in.lookups * sizeof(int);
	SD.mat_samples = (int *) malloc(sz);
	total_sz += sz;
	SD.length_mat_samples = in.lookups;
	
	if( mype == 0)	printf("Allocated an additional %.0lf MB of data on GPU.\n", total_sz/1024.0/1024.0);
	
	////////////////////////////////////////////////////////////////////////////////
	// Begin Actual Simulation 
	////////////////////////////////////////////////////////////////////////////////
	
	////////////////////////////////////////////////////////////////////////////////
	// Sample Materials and Energies
	////////////////////////////////////////////////////////////////////////////////
	#pragma omp parallel for schedule(dynamic, 100)
	for( i = 0; i < in.lookups; i++ )
	{
		// Set the initial seed value
		uint64_t seed = STARTING_SEED;	

		// Forward seed to lookup index (we need 2 samples per lookup)
		seed = fast_forward_LCG(seed, 2*i);

		// Randomly pick an energy and material for the particle
		double p_energy = LCG_random_double(&seed);
		int mat         = pick_mat(&seed); 

		SD.p_energy_samples[i] = p_energy;
		SD.mat_samples[i] = mat;
	}
	if(mype == 0) printf("finished sampling...\n");
	
	////////////////////////////////////////////////////////////////////////////////
	// Sort by Material
	////////////////////////////////////////////////////////////////////////////////
	
	start = get_time();

	quickSort_parallel_i_d(SD.mat_samples, SD.p_energy_samples, in.lookups, in.nthreads);

	stop = get_time();

	if(mype == 0) printf("Material sort took %.3lf seconds\n", stop-start);
	
	////////////////////////////////////////////////////////////////////////////////
	// Sort by Energy
	////////////////////////////////////////////////////////////////////////////////
	
	start = get_time();
	
	// Count up number of each type of sample. 
	int num_samples_per_mat[12] = {0};
	for( int l = 0; l < in.lookups; l++ )
		num_samples_per_mat[ SD.mat_samples[l] ]++;

	// Determine offsets
	int offsets[12] = {0};
	for( int m = 1; m < 12; m++ )
		offsets[m] = offsets[m-1] + num_samples_per_mat[m-1];
	
	stop = get_time();
	if(mype == 0) printf("Counting samples and offsets took %.3lf seconds\n", stop-start);
	start = stop;

	// Sort each material type by energy level
	int offset = 0;
	for( int m = 0; m < 12; m++ )
		quickSort_parallel_d_i(SD.p_energy_samples + offsets[m],SD.mat_samples + offsets[m], num_samples_per_mat[m], in.nthreads);

	stop = get_time();
	if(mype == 0) printf("Energy Sorts took %.3lf seconds\n", stop-start);
	
	////////////////////////////////////////////////////////////////////////////////
	// Perform lookups for each material separately
	////////////////////////////////////////////////////////////////////////////////
	start = get_time();

	unsigned long long verification = 0;

	// Individual Materials
	offset = 0;
	for( m = 0; m < 12; m++ )
	{
		#pragma omp parallel for schedule(dynamic,100) reduction(+:verification)
		for( i = offset; i < offset + num_samples_per_mat[m]; i++)
		{
			#ifdef AML
			int * num_nucs = aml_replicaset_hwloc_local_replica(SD.num_nucs_replica);
			double * concs = aml_replicaset_hwloc_local_replica(SD.concs_replica);
			double * unionized_energy_array = aml_replicaset_hwloc_local_replica(SD.unionized_energy_array_replica);
			int * index_grid = aml_replicaset_hwloc_local_replica(SD.index_grid_replica);
			NuclideGridPoint * nuclide_grid = aml_replicaset_hwloc_local_replica(SD.nuclide_grid_replica);
			#else
			int * num_nucs = SD.num_nucs;
			double * concs = SD.concs;
			double * unionized_energy_array = SD.unionized_energy_array;
			int * index_grid = SD.index_grid;
			NuclideGridPoint * nuclide_grid = SD.nuclide_grid;
			#endif

			// load pre-sampled energy and material for the particle
			double p_energy = SD.p_energy_samples[i];
			int mat         = SD.mat_samples[i]; 

			double macro_xs_vector[5] = {0};

			// Perform macroscopic Cross Section Lookup
			calculate_macro_xs(
					p_energy,        // Sampled neutron energy (in lethargy)
					mat,             // Sampled material type index neutron is in
					in.n_isotopes,   // Total number of isotopes in simulation
					in.n_gridpoints, // Number of gridpoints per isotope in simulation
					num_nucs,     // 1-D array with number of nuclides per material
					concs,        // Flattened 2-D array with concentration of each nuclide in each material
					unionized_energy_array, // 1-D Unionized energy array
					index_grid,   // Flattened 2-D grid holding indices into nuclide grid for each unionized energy level
					nuclide_grid, // Flattened 2-D grid holding energy levels and XS_data for all nuclides in simulation
					SD.mats,         // Flattened 2-D array with nuclide indices defining composition of each type of material
					macro_xs_vector, // 1-D array with result of the macroscopic cross section (5 different reaction channels)
					in.grid_type,    // Lookup type (nuclide, hash, or unionized)
					in.hash_bins,    // Number of hash bins used (if using hash lookup type)
					SD.max_num_nucs  // Maximum number of nuclides present in any material
					);

			// For verification, and to prevent the compiler from optimizing
			// all work out, we interrogate the returned macro_xs_vector array
			// to find its maximum value index, then increment the verification
			// value by that index. In this implementation, we prevent thread
			// contention by using an OMP reduction on the verification value.
			// For accelerators, a different approach might be required
			// (e.g., atomics, reduction of thread-specific values in large
			// array via CUDA thrust, etc).
			double max = -1.0;
			int max_idx = 0;
			for(int j = 0; j < 5; j++ )
			{
				if( macro_xs_vector[j] > max )
				{
					max = macro_xs_vector[j];
					max_idx = j;
				}
			}
			verification += max_idx+1;
		}
		offset += num_samples_per_mat[m];
	}
	
	stop = get_time();
	if(mype == 0) printf("XS Lookups took %.3lf seconds\n", stop-start);
	return verification;
}

