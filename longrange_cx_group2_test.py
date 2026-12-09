import os

from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister, transpile
from iqm.qiskit_iqm import IQMProvider 

#circuit implementation here:
def longrange_cx(qubit_map):
    num_qubits = len(qubit_map)
    anc_qubits = num_qubits - 2
    
    qr = QuantumRegister(num_qubits, 'q')
    cr1 = ClassicalRegister(anc_qubits // 2, 'c1') 
    cr2 = ClassicalRegister(anc_qubits - anc_qubits // 2, 'c2')
    cr3 = ClassicalRegister(2, 'c3')
    qc = QuantumCircuit(qr,cr1,cr2, cr3)    

    #adding base gates
    qc.h(0)
    qc.cx(qr[0], 1)
    for i in range(2,anc_qubits+1,2):
        qc.h(i)
        qc.cx(i, i+1)
    for i in range(1,anc_qubits+1,2):
        qc.cx(i, i+1)
        qc.h(i)
    
    #Measuring ancilla qubits and resetting them
    #Checking parity of the classical bits
    for i in range(2,anc_qubits+1,2):
        qc.measure(i, cr1[i//2-1])
        if i+2 == num_qubits:
            with qc.if_test((cr1[i//2-1], 1)):
                        qc.x(i+1)
        else:  
            with qc.if_test((cr1[i//2-1], 1)):
                qc.x(i+2)
    
    for i in reversed(range(1,anc_qubits+1,2)):
        qc.measure(i, cr2[i//2])
        if i == 1:
            with qc.if_test((cr2[i//2], 1)):
                 qc.z(i-1)
        else:
            with qc.if_test((cr2[i//2], 1)):
                 qc.x(i-2)
    qc.measure(qr[0], cr3[0])
    qc.measure(qr[-1], cr3[1])
    return qc

#setting up backend
Q50_CORTEX_URL = os.getenv('Q50_CORTEX_URL')

provider_q50 = IQMProvider(Q50_CORTEX_URL, quantum_computer="q50")
backend_q50 = provider_q50.get_backend()

#qubit mapping for transpilation
#["QB1", "QB5", "QB11", "QB19", "QB27", "QB28", "QB20", "QB12", "QB6", "QB7", "QB13", "QB21", "QB14", "QB2"]
qubit_mapping = [backend_q50.qubit_name_to_index(q) for q in ["QB1", "QB5", "QB11", "QB19", "QB27", "QB28", "QB20", "QB21", "QB13", "QB12", "QB6", "QB7"]]
#circuit batching 
qc_cx = longrange_cx(qubit_mapping)
transpiled_qc = transpile(qc_cx, backend=backend_q50, initial_layout=qubit_mapping)

#job execution
shots = 1000
job = backend_q50.run(transpiled_qc, shots=shots)
result = job.result()

# You can retrieve the job at a later date with backend.retrieve_job(job_id)
# Uncomment the following lines to get more information about your submitted job
print("Job ID: ", job.job_id())
#print(result.circuits)
#exp_result = job.result()._get_experiment('Long range cx-gate')
print("Calibration Set ID: ", result.parameters.calibration_set_id)
print(result.parameters.qubit_mapping)
print(result.parameters.shots)

counts = result.get_counts()
print(counts)
