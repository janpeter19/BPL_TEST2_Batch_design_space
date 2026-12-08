# Setup data TEST2_Batch_with_noise_pyfmi 
# Author: Jan Peter Axelsson
#------------------------------------------------------------------------------------------------------------------
# 2026-08-28 - Created from script that originates back in the fall 2022. Today FMU uses BPL 2.3.2.
# 2026-09-14 - Move definition of stateValue to the fmu_explore_pyfmi module ver 1.2.0.
# 2026-09-28 - Decrease the framework to what is necessary and move matlotlib to the other setup-file
# 2026-09-28 - Change indentaiton from 3 spaces to 4
# 2026-12-08 - Keep model just for option, and extract MSL_usage, MSL_version, and BPL_version
# 2026-12-08 - Change to time_discrete_states and introduce clean-up section at the end
#------------------------------------------------------------------------------------------------------------------

#--------------------------------------------------------------------------------------------------
#  Framework
#--------------------------------------------------------------------------------------------------

# Setup framework
import platform
import locale
from pyfmi import load_fmu

# Set the environment - for Linux a JSON-file in the FMU is read
if platform.system() == 'Linux': 
    locale.setlocale(locale.LC_ALL, 'en_US.UTF-8')

#--------------------------------------------------------------------------------------------------
#  Setup application FMU
#--------------------------------------------------------------------------------------------------

# Provde the right FMU and load for different platforms in user dialogue:
if platform.system() == 'Windows':
    print('Windows - run FMU pre-compiled JModelica 2.14')
    flag_vendor = 'JM'
    flag_type = 'CS'
    fmu_model ='BPL_TEST2_BatchWithNoise_windows_jm_cs.fmu'        
    model = load_fmu(fmu_model, log_level=0)  
elif platform.system() == 'Linux':
    flag_vendor = 'OM'
    flag_type = 'ME'
    if flag_vendor in ['OM','om']:
        print('Linux - run FMU pre-compiled OpenModelica') 
        if flag_type in ['CS','cs']:         
            fmu_model ='BPL_TEST2_BatchWithNoise_linux_om_cs.fmu'    
            model = load_fmu(fmu_model, log_level=0) 
        if flag_type in ['ME','me']:         
            fmu_model ='BPL_TEST2_BatchWithNoise_linux_om_me.fmu'    
            model = load_fmu(fmu_model, log_level=0)
    else:    
        print('There is no FMU for this platform')

# Provide various opts-profiles
if flag_type in ['CS', 'cs']:
    opts_std = model.simulate_options()
    opts_std['silent_mode'] = True
    opts_std['ncp'] = 500 
    opts_std['result_handling'] = 'binary'     
elif flag_type in ['ME', 'me']:
    opts_std = model.simulate_options()
    opts_std["CVode_options"]["verbosity"] = 50 
    opts_std['ncp'] = 500 
    opts_std['result_handling'] = 'binary'  
else:    
    print('There is no FMU for this platform')
  
# Provide various MSL and BPL versions
if flag_vendor in ['JM', 'jm']:
    MSL_usage = model.get('MSL.usage')[0]
    MSL_version = model.get('MSL.version')[0]
    BPL_version = model.get('BPL.version')[0]
elif flag_vendor in ['OM', 'om']:
    MSL_usage = '4.1.0 - used components: Noise.NormalNoise' 
    MSL_version = '4.1.0'
    BPL_version = 'Bioprocess Library version 2.3.2' 
else:    
    print('There is no FMU for this platform')

#--------------------------------------------------------------------------------------------------
#  Specific application constructs: parValue, parLocation, parCheck, diagrams, ax, lines
#--------------------------------------------------------------------------------------------------

# Simulation time
simulationTime = 5.0

# Dictionary of time discrete states
time_discrete_states = {} 

# Define a minimal compoent list of the model as a starting point for describe('parts')
component_list_minimum = ['bioreactor', 'bioreactor.culture']

# Process diagram on disk
fmu_process_diagram ='BPL_TEST2_Batch_with_noise_om.png'

# Create dictionaries parValue[] and parLocation[]
parValue = {}
parValue['V_start'] = 1.0
parValue['VX_start'] = 1.0
parValue['VS_start'] = 10.0

parValue['Y'] = 0.5
parValue['qSmax'] = 1.0
parValue['Ks'] = 0.1

parValue['S_min'] = 1.0
parValue['time_final_max'] = 6.0
parValue['X_final_min'] = 5.0
parValue['sigma'] = 0.48

parValue['samplePeriod'] = 0.1
parValue['seed'] = 1
parValue['useGlobalSeed'] = False
parValue['useAutomaticLocalSeed'] = False

parLocation = {}
parLocation['V_start'] = 'bioreactor.V_start'
parLocation['VX_start'] = 'bioreactor.m_start[1]' 
parLocation['VS_start'] = 'bioreactor.m_start[2]' 

parLocation['Y'] = 'bioreactor.culture.Y'
parLocation['qSmax'] = 'bioreactor.culture.qSmax'
parLocation['Ks'] = 'bioreactor.culture.Ks'

parLocation['S_min'] = 'monitor.S_min'
parLocation['time_final_max'] = 'monitor.time_final_max'
parLocation['X_final_min'] = 'monitor.X_final_min'
parLocation['sigma'] = 'sensor.sigma'

parLocation['samplePeriod'] = 'sensor.samplePeriod'
parLocation['seed'] = 'sensor.noise.fixedLocalSeed'
parLocation['useGlobalSeed'] = 'sensor.noise.useGlobalSeed'
parLocation['useAutomaticLocalSeed'] = 'sensor.noise.useAutomaticLocalSeed'

# Extra only for describe()
parLocation['mu'] = 'bioreactor.culture.mu'

# Parameter value check - especially for hysteresis to avoid runtime error
parCheck = []
parCheck.append("parValue['Y'] > 0")
parCheck.append("parValue['qSmax'] > 0")
parCheck.append("parValue['Ks'] > 0")
parCheck.append("parValue['V_start'] > 0")
parCheck.append("parValue['VX_start'] >= 0")
parCheck.append("parValue['VS_start'] >= 0")

# Create list of diagrams to be plotted by simu()
diagrams = []

# Create an empty list axes to be defined in newplot() and plotted by simu() or show()
ax = []

# Create list of pens for the diagrams
lines = ['-','--',':','-.']

#------------------------------------------------------------------------------------------------------------------
#  Clean-up
#------------------------------------------------------------------------------------------------------------------

del model