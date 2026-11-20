import numpy as np
from geneticalgorithm import geneticalgorithm as ga
import os

# desired pressure
pdes = 10 # minimum pressure to serve all demands necessary
demand_factor = 1 # multiplier for all nodal demand in the network

# dummy variables
of_best = 1e10
diam_best = ''

def of(x):
	# standard diameters to choose from
	st_diams = np.array([50.,63.,75.,100.,125.,150.,200.,250.,300.,350.,400.,450.,500.,600.,700.,800.])
	# converting x (that is an integer between 0 and 15 in general) to st. diameters
	x = st_diams[x.astype(int)]

	# saving the diam values to file
	np.savetxt('diameter2.txt', x)
	# running the simulation, it loads diameter.txt and writes of.txt with the results
	os.system('./relative_shortfall.out ' + case_name + ' of2 ' + str(pdes) + ' ' + str(demand_factor))
	# loading the result from the file
	f = open("of2.txt", "r")
	of = f.read()
	of = np.array(of)
	of = of.astype(float)

	global of_best

	# saving the best just for sure
	if of_best>of:
		of_best
		of_best = of
		diam_best = x
		print(of_best)
		of_best_np = np.array([of_best])
		np.savetxt('of_best2.txt', of_best_np)
		np.savetxt('diameter_best2.txt', diam_best)

	return of

# possible networks, we will see which to use later
# "villasor", "ferto", "sanchegy", "buk", "lovo", "nagycenk", "vashegy", "varis", "becsidomb", "tomalom", "szakov", "kohegy", "harka", "pozsonyiut", "sopronkovesd", "dudlesz", "ivan", "agyagosszergeny", "kofejto", "simasag", "acsad", "csaford", "nagylozs", "balf", "csapod", "und", "rojtokmuzsaj", "brennberg", "pusztacsalad", "kutyahegy", "nyarliget", "meszlen", "fertoujlak", "gorbehalom", "tozeggyarmajor", "ebergoc", "csillahegy", "jerevan", "gloriette", "alomhegy", "ohermes", "ujhermes"

# case name
case_name = "balf_mat_year_simp"

# getting the number of pipelines to know the number of unknowns and the length of diameter.txt
os.system('./relative_shortfall.out ' + case_name + ' pn')
f = open("pn.txt", "r")
pn = f.read()
pn = int(pn)

# setting the boundaries for the unkowns, it will be converted to st. diams, i.e. 0->50, 1->63, etcc
varbound=np.ones((pn,2))
varbound[:,0] = 0
varbound[:,1] = 5

# to have discrete inputs
vartype=np.full(pn,'int')

algorithm_param = {'max_num_iteration': None,\
                   'population_size':1000,\
                   'mutation_probability':0.1,\
                   'elit_ratio': 0.01,\
                   'crossover_probability': 0.5,\
                   'parents_portion': 0.3,\
                   'crossover_type':'uniform',\
                   'max_iteration_without_improv':None}

# setting the ga
model=ga(function=of,dimension=pn,variable_type_mixed=vartype,variable_boundaries=varbound,algorithm_parameters=algorithm_param)
# actually running the ga
model.run()


