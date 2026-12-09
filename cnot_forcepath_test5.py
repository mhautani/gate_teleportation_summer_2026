import os

from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister, transpile
from iqm.qiskit_iqm import IQMProvider

#circuit implementation here:

#setting up backend
Q50_CORTEX_URL = os.getenv('Q50_CORTEX_URL')

provider_q50 = IQMProvider(Q50_CORTEX_URL, quantum_computer="q50")
backend_q50 = provider_q50.get_backend()

#qubit mapping for transpilation
qubit_map = [backend_q50.qubit_name_to_index(q) for q in ["QB1", "QB5", "QB11", "QB19", "QB27", "QB28", "QB20", "QB21", "QB13", "QB12", "QB6", "QB7"]]

coupling_map = [[0,4],[4,10],[10,18],[18,26],[26,27],[27,19],[19,20],[20,12] ,[12,11],[11,5],[5,6]]


#circuit batching

num_qubits = len(qubit_map)

qr = QuantumRegister(num_qubits, 'q')
cr = ClassicalRegister(2, 'c')
qc = QuantumCircuit(qr, cr)

qc.h(0)
qc.cx(0,-1)
qc.measure(0,cr[0])
qc.measure(-1,cr[1])
tr_qc = transpile(qc, 
                  backend=backend_q50, 
                  initial_layout=qubit_map, 
                  optimization_level=1, 
                  routing_method=None, 
                  layout_method="trivial", 
                  coupling_map=coupling_map)

#job execution
shots = 1000
job = backend_q50.run(tr_qc, shots=shots)
result = job.result()

# You can retrieve the job at a later date with backend.retrieve_job(job_id)
# Uncomment the following lines to get more information about your submitted job
print("Job ID: ", job.job_id())
print("Depth: ", tr_qc.depth())
print(result.circuits)
#exp_result = job.result()._get_experiment('Long range cx-gate')
print("Calibration Set ID: ", result.parameters.calibration_set_id)
print(result.parameters.qubit_mapping)
print(result.parameters.shots)

counts = result.get_counts()
print(counts)
