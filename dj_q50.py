from mqt.bench import get_benchmark, BenchmarkLevel
from mqt.bench.targets import get_target_for_gateset
from qiskit import QuantumCircuit, ClassicalRegister, QuantumRegister, transpile
from iqm.qiskit_iqm import IQMProvider
from fiqci.ems import FiQCISampler
import numpy as np
import os
from qiskit.transpiler.passes import RemoveBarriers


benchmark_name = "dj"
num_of_qubits = 4

qr = QuantumRegister(num_of_qubits, name="q1")
circuit = QuantumCircuit(qr)

print(f"Processing {benchmark_name} with {num_of_qubits} qubits...")
qc_algorithmic_level = get_benchmark(benchmark=benchmark_name, 
                                     level=BenchmarkLevel.NATIVEGATES, 
                                     circuit_size=num_of_qubits,
                                     target=get_target_for_gateset('ibm_eagle', num_qubits=num_of_qubits)
                                    )

qc = circuit.compose(qc_algorithmic_level, [x for x in range(num_of_qubits)])


Q50_CORTEX_URL = os.getenv('Q50_CORTEX_URL')

provider_q50 = IQMProvider(Q50_CORTEX_URL, quantum_computer="q50")
backend_q50 = provider_q50.get_backend()

qubit_map = [backend_q50.qubit_name_to_index(q) for q in ["QB28", "QB20", "QB12", "QB6"]]

transpiled_circuit = transpile(RemoveBarriers()(qc), backend_q50, 
                                           optimization_level=3, initial_layout=qubit_map)

shots = 10000
print("Transpiled Final circuit depth and gates:")
print(transpiled_circuit.depth(), transpiled_circuit.count_ops())
job = backend_q50.run(transpiled_circuit, shots=shots)
result = job.result()

# You can retrieve the job at a later date with backend.retrieve_job(job_id)
# Uncomment the following lines to get more information about your submitted job
print("Job ID: ", job.job_id())
print(result.circuits)
#exp_result = job.result()._get_experiment('Long range cx-gate')
print("Calibration Set ID: ", result.parameters.calibration_set_id)
print(result.parameters.qubit_mapping)
print(result.parameters.shots)

counts = result.get_counts()
print(counts)

