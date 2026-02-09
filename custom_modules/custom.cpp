#include "./custom.h"
#include "../BioFVM/BioFVM_microenvironment.h"

void create_cell_types(void)
{
	// set the random seed
	SeedRandom(parameters.ints("random_seed"));

	/*
	   Put any modifications to default cell definition here if you
	   want to have "inherited" by other cell types.

	   This is a good place to set default functions.
	*/

	initialize_default_cell_definition();
	cell_defaults.phenotype.secretion.sync_to_microenvironment(&microenvironment);

	cell_defaults.functions.volume_update_function = standard_volume_update_function;
	cell_defaults.functions.update_velocity = standard_update_cell_velocity;

	cell_defaults.functions.update_migration_bias = NULL;
	cell_defaults.functions.update_phenotype = NULL; // update_cell_and_death_parameters_O2_based;
	cell_defaults.functions.custom_cell_rule = NULL;
	cell_defaults.functions.contact_function = NULL;

	cell_defaults.functions.add_cell_basement_membrane_interactions = NULL;
	cell_defaults.functions.calculate_distance_to_membrane = NULL;

	/*
	   This parses the cell definitions in the XML config file.
	*/

	initialize_cell_definitions_from_pugixml();

	/*
	   Put any modifications to individual cell definitions here.

	   This is a good place to set custom functions.
	*/

	cell_defaults.functions.update_phenotype = phenotype_function;
	cell_defaults.functions.custom_cell_rule = custom_function;
	cell_defaults.functions.contact_function = contact_function;

	Cell_Definition *pCD = find_cell_definition("cancer");
	pCD->functions.update_phenotype = cancer_phenotype;
	/*
	   This builds the map of cell definitions and summarizes the setup.
	*/

	build_cell_definitions_maps();
	display_cell_definitions(std::cout);

	return;
}

void setup_microenvironment(void)
{
	// set domain parameters

	// put any custom code to set non-homogeneous initial conditions or
	// extra Dirichlet nodes here.

	// initialize BioFVM

	initialize_microenvironment();

	return;
}

void setup_tissue(void)
{
	double Xmin = microenvironment.mesh.bounding_box[0];
	double Ymin = microenvironment.mesh.bounding_box[1];
	double Zmin = microenvironment.mesh.bounding_box[2];

	double Xmax = microenvironment.mesh.bounding_box[3];
	double Ymax = microenvironment.mesh.bounding_box[4];
	double Zmax = microenvironment.mesh.bounding_box[5];

	if (default_microenvironment_options.simulate_2D == true)
	{
		Zmin = 0.0;
		Zmax = 0.0;
	}

	double Xrange = Xmax - Xmin;
	double Yrange = Ymax - Ymin;
	double Zrange = Zmax - Zmin;

	// create some of each type of cell

	Cell *pC;

	double max_distance = parameters.doubles("max_initial_distance");
	// place cancer cells
	
	// ovcar cells
	Cell_Definition* pCD = find_cell_definition( "cancer" );
	
	if (parameters.ints("cancer_type")==0)
	{
		for( int k=0 ; k < (parameters.ints( "number_of_cancer_cells" )/2); k++ )
		{
			std::vector<double> position = {0,0,0};
			double r = cbrt(UniformRandom())* max_distance /5*4;
			double theta = UniformRandom() * 6.2831853;
			double rho = UniformRandom() * 6.2831853;
			position[0] = r*cos(theta)*sin(rho);
			position[1] = r*sin(theta)*sin(rho);
			position[2] = r*cos(rho);

			pC = create_cell( *pCD );
			pC->assign_position( position );
		}
		std::cout << "Placing cells of type " << "Ovcar" << " ... " << std::endl;
	}
	
	//skov cells
	if (parameters.ints("cancer_type")==1)
	{
		for( int k=0 ; k < parameters.ints( "number_of_cancer_cells" ); k++ )
		{
			std::vector<double> position = {0,0,0};
			double r = cbrt(UniformRandom())* max_distance;
			double theta = UniformRandom() * 6.2831853;
			double rho = UniformRandom() * 6.2831853;
			position[0] = r*cos(theta)*sin(rho);
			position[1] = r*sin(theta)*sin(rho);
			position[2] = r*cos(rho);

			pC = create_cell( *pCD );
			pC->assign_position( position );
		}
		std::cout << "Placing cells of type " << "Skov" << " ... " << std::endl;
	}

	std::cout << std::endl;

	// load cells from your CSV file (if enabled)
	load_cells_from_pugixml();

	return;
}

std::vector<std::string> my_coloring_function(Cell *pCell)
{
	return paint_by_number_cell_coloring(pCell);
}

void phenotype_function(Cell *pC, Phenotype &phenotype, double dt)
{
	return;
}

void custom_function(Cell *pC, Phenotype &phenotype, double dt)
{
	return;
}

void contact_function(Cell *pMe, Phenotype &phenoMe, Cell *pOther, Phenotype &phenoOther, double dt)
{
	return;
}
	

void cancer_phenotype(Cell *pC, Phenotype &p, double dt)
{

	// find my cell definition for cancer cells
	Cell_Definition *pCD = find_cell_definition("cancer");

	static int nO2 = microenvironment.find_density_index("oxygen");
	static int nmed = microenvironment.find_density_index("media");
	static int nsig = microenvironment.find_density_index("signal");
	static int npac = microenvironment.find_density_index("paclitaxel");

	static int nNecro = p.death.find_death_model_index("Necrosis");
	static int nApop = p.death.find_death_model_index("Apoptosis");
	static int nC = pC->custom_data.find_variable_index("cadherin_level"); 

	double pO2 = pC->nearest_density_vector()[nO2];
	double pmed = pC->nearest_density_vector()[nmed];
	double psig = pC->nearest_density_vector()[nsig];
	double ppac = pC->nearest_density_vector()[npac];

	double base_prof_rate = pCD->phenotype.cycle.data.transition_rate(0, 1);
	double base_apop_rate = pCD->phenotype.death.rates[nApop];
	
	double media_multiplier = pC->custom_data["pmed_proliferation_impact"];
	double media_rate = pC->custom_data["pmed_transition_impact"];
	double oxygen_rate = 0.0;
	double signal_on = 0.0;
	double base_prob = 0.0;
	double base_rate = 0.0;
	double apop_rate = 0.0;
	double cycle_rate = 0.0;
	double paclit_apop_multiplier = 1.0;

	// generation of behaviour functions

	if (pmed < pC->custom_data["pmed_proliferation_saturation"])
	{
		media_multiplier = pC->custom_data["pmed_proliferation_impact"] * pmed / pC->custom_data["pmed_proliferation_saturation"];
	}
	
	if (pmed < pC->custom_data["pmed_transition_saturation"])
	{
		media_rate = pC->custom_data["pmed_transition_impact"] * pmed / pC->custom_data["pmed_transition_saturation"];
	}
	
	if (pO2 < pC->custom_data["pO2_transition_saturation"])
	{
		oxygen_rate = pC->custom_data["pO2_transition_impact"] - pC->custom_data["pmed_transition_impact"] * pO2 / pC->custom_data["pO2_transition_saturation"];
	}
	
	if (psig > pC->custom_data["bystander_threshold"])
	{
		signal_on = pC->custom_data["psig_transition_impact"] ;
	}
	
	base_rate = pC->custom_data["base_ovcar_prob"] * pC->custom_data[nC] / 13;
	
	if (p.death.dead == true)
	{
		p.secretion.set_all_secretion_to_zero();
		p.secretion.set_all_uptake_to_zero();
		pC->functions.update_phenotype = NULL;
	}
	
	// calculation of emt probabilities, birth, and death rates
	
	if (parameters.ints("cancer_type")==0)
	{
		base_prob = base_rate + media_rate + oxygen_rate + signal_on;
	    apop_rate = base_apop_rate;
		cycle_rate = base_prof_rate * (1.0 - media_multiplier * 0.5) * (1.0 - pC->custom_data[nC] / 26);
	}
	
	if (parameters.ints("cancer_type")==1)
	{
		base_prob = pC->custom_data["skov_multiplier"] * (base_rate + media_rate + oxygen_rate + signal_on);
	    apop_rate = base_apop_rate / 10.0;
		cycle_rate = base_prof_rate * (1.0 + media_multiplier * 0.5) * (1.0 - pC->custom_data[nC] / 26) / 10.0;
	}

	if ((pO2 > pC->custom_data["pO2_transition_threshold"]) && (parameters.ints("cancer_type")==1))
	{
		pC->custom_data[nC] = 0;
	}
	
	else if (0<= pC->custom_data[nC] && pC->custom_data[nC]<=12)
	{
		double r=UniformRandom();
		if (r < (base_prob * 1.2))
		{
			pC->custom_data[nC] = pC->custom_data[nC] +1;
		}
	}
	
	if (ppac > 1.0)
		{
			paclit_apop_multiplier = (1 + ppac) * (1 - pC->custom_data[nC] / 26);
		}
	
	
	p.secretion.secretion_rates[nsig] = 50*pow(pC->custom_data[nC], 4)/(pow(6.5, 4)+pow(pC->custom_data[nC], 4));
	
	p.death.rates[nApop] = apop_rate * paclit_apop_multiplier;
	p.cycle.data.transition_rate(0, 1) = cycle_rate ; // /paclit_cycle_multiplier;
}


// introducing the drug at the chosen time

void drug_administration()
{
	static int npac = microenvironment.find_density_index("paclitaxel");
	double drug_value = parameters.doubles("paclitaxel_dosage");
	double drug_on = false;
	
    if (PhysiCell_globals.current_time >= parameters.doubles("paclitaxel_start_time")*60-0.5*diffusion_dt && PhysiCell_globals.current_time < parameters.doubles("paclitaxel_start_time")*60+0.5*diffusion_dt)
	{
		for( int i=0 ; i <= 68920; i++ )
		microenvironment(i)[npac] = drug_value;
	}
	
}

std::vector<std::string> custom_coloring_function( Cell* pC )
{
	std::vector<std::string> output = paint_by_number_cell_coloring(pC);
	// get cell definitions
	static Cell_Definition* pCD = find_cell_definition( "cancer" );
	int nC = pC->custom_data.find_variable_index( "cadherin_level" );
	// get cadherin rating
	double s = pC->custom_data[nC];
	// make color
	int color = (int) round( 19.6 * s );
	char szColor [1024];
	
	sprintf( szColor, "rgb(%u,%u,%u)", color, 255-color, 0);
	// modify output
	output[0] = szColor;
	output[2] = szColor;
	output[3] = szColor;
	return output;
}
