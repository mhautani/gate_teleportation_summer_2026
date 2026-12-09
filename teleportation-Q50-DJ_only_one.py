#Teleportation function used here is not optimal implementation, the function chains the classically controlled gates through ancilla qubits
from __future__ import division
from mqt.bench import get_benchmark, BenchmarkLevel
from mqt.bench.targets import get_target_for_gateset
from qiskit import QuantumCircuit, ClassicalRegister, QuantumRegister
from qiskit_aer import AerSimulator
from qiskit.providers.fake_provider import GenericBackendV2
from qiskit.transpiler import CouplingMap
from qiskit import transpile
from qiskit.transpiler.passes import RemoveBarriers
from qiskit import qasm3
#from qiskit.result import marginal_counts
from iqm.qiskit_iqm import IQMProvider
from pyparsing import (Literal, CaselessLiteral, Word, Combine, Group, Optional,
                       ZeroOrMore, Forward, nums, alphas, one_of)
import math
import operator
from qiskit.providers.fake_provider import GenericBackendV2
from iqm.qiskit_iqm import IQMFakeAphrodite
from fiqci.ems import FiQCISampler
from qiskit.result import marginal_counts
from qiskit import qpy

# https://mqt.readthedocs.io/projects/bench/en/latest/Benchmark_selection.html

from qiskit.circuit.classical import expr
from qiskit.circuit.library import CPhaseGate, RZGate

import numpy as np
import os


def U_teleport_distance(U, distance, acr, reset=False):
    qr = QuantumRegister(distance+2, name='q')
    #acr = ClassicalRegister(distance, name='ac')

    qc = QuantumCircuit(qr)
    qc.add_register(acr)

    if distance == 1:
        raise ValueError(f"Teleportation needs at least one ebit'")
    elif distance % 2 == 0:
        for i in range(distance//2):
            qc.h(2*i+1)
            qc.cx(2*i+1, 2*i+2)
        for j in range(distance//2):
            qc.cx(2*j, 2*j+1)
            qc.measure(2*j+1, acr[2*j+1])

            if reset == True:
                qc.reset(2*j+1)

#######################################################################

        if distance/2 == 1:
            with qc.if_test((acr[1], 1)):
                qc.x(distance)

        elif distance/2 == 2:
            _condition = expr.bit_xor(acr[1],acr[3])
            with qc.if_test(_condition):
                qc.x(distance)
        
        else:
            _condition = expr.bit_xor(acr[1],acr[3])
            for j in range(2, distance//2):
                _condition = expr.bit_xor(_condition, acr[2*j+1])
            with qc.if_test(_condition):
                qc.x(distance)

#######################################################################

        qc.append(U, [distance,distance+1])
        for k in range(distance//2):
            qc.h(2*k+2)
            qc.measure(2*k+2, acr[2*k])

            if reset == True:
                qc.reset(2*k+2)

#######################################################################

        if distance/2 == 1:
            with qc.if_test((acr[0], 1)):
                qc.z(0)

        elif distance/2 == 2:
            _condition = expr.bit_xor(acr[0],acr[2])
            with qc.if_test(_condition):
                qc.z(0)
        
        else:
            _condition = expr.bit_xor(acr[0],acr[2])
            for j in range(2, distance//2):
                _condition = expr.bit_xor(_condition, acr[2*j])
            with qc.if_test(_condition):
                qc.z(0)

#######################################################################
    else:
        for i in range(1, (distance)//2 + 1):
            qc.h(2*i)
        for j in range(distance//2 + 1):
            qc.cx(2*j, 2*j+1)
        for k in range(distance//2):
            qc.cx(2*k+1, 2*k+2)
 
        for l in range(1, distance//2 + 1):
            qc.measure(2*l, acr[2*l-1])
 
            if reset == True:
                qc.reset(2*l)

#######################################################################

        if distance//2 == 1:
            with qc.if_test((acr[1], 1)):
                qc.x(distance)

        elif distance//2 == 2:
            _condition = expr.bit_xor(acr[1],acr[3])
            with qc.if_test(_condition):
                qc.x(distance)
        
        else:
            _condition = expr.bit_xor(acr[1],acr[3])
            for j in range(3, distance//2 + 1):
                _condition = expr.bit_xor(_condition, acr[2*j-1])
            with qc.if_test(_condition):
                qc.x(distance)

#######################################################################
        
        qc.append(U, [distance,distance+1])

        for m in range(distance//2 + 1):
            qc.h(2*m+1)
            qc.measure(2*m+1, acr[2*m])
            
            if reset == True:
                qc.reset(2*m+1)

#######################################################################

        if distance//2 == 1:
            _condition = expr.bit_xor(acr[0],acr[2])
            with qc.if_test(_condition):
                qc.z(0)
        
        else:
            _condition = expr.bit_xor(acr[0],acr[2])
            for j in range(2, distance//2 + 1):
                _condition = expr.bit_xor(_condition, acr[2*j])
            with qc.if_test(_condition):
                qc.z(0)

#######################################################################
        
    return qc

def telep_U(U, circuit, aux_qubits, tar_qubits, creg, reset=False):

    path = [tar_qubits[0]] + aux_qubits + [tar_qubits[1]]
    distance = len(aux_qubits)

    circuit_telep = circuit.compose(U_teleport_distance(U, distance, creg, reset=reset), qubits = path, clbits=creg)
    return circuit_telep

def CX_teleport_distance_chain(distance, acr, reset=False): #not optimal implementation, no qubit resets
    qr = QuantumRegister(distance+2, name='q')
    #cr = ClassicalRegister(2, name='c')
    #acr = ClassicalRegister(distance, name='ac')

    qc = QuantumCircuit(qr)
    qc.add_register(acr)
    if distance == 1:
        raise ValueError(f"Teleportation needs at least one ebit'")
    elif distance % 2 == 0:
        for i in range(distance//2):
            qc.h(2*i+2)
            qc.cx(2*i, 2*i+1)
        qc.cx(distance, distance+1)
        for j in range(distance//2):
            qc.cx(2*j+1, 2*j+2)
            qc.h(2*j+1)
        qc.barrier()


#######################################################################

        for l in range(distance//2):
            qc.measure(2*l+2, acr[2*l])
            if 2*l == distance-2:
                with qc.if_test((acr[2*l], 1)):
                    qc.x(2*l+3)
            else:  
                with qc.if_test((acr[2*l], 1)):
                    qc.x(2*l+4)
    
        for m in reversed(range(distance//2)):
            qc.measure(2*m+1, acr[2*m+1])
            if (2*m+1) == 1:
                with qc.if_test((acr[2*m+1], 1)):
                    qc.z(0)
            else:
                with qc.if_test((acr[2*m+1], 1)):
                    qc.x(2*m-1)

#######################################################################

    else:
        for i in range(1, (distance)//2 + 1):
            qc.h(2*i)
        for j in range(distance//2 + 1):
            qc.cx(2*j, 2*j+1)
        for k in range(distance//2 + 1):
            qc.cx(2*k+1, 2*k+2)
        for m in range(distance//2 + 1):
            qc.h(2*m+1)
            
        qc.barrier()


#######################################################################

        for n in range(distance//2):
            qc.measure(2*n+2, acr[2*n+1])
            if 2*n == distance-2:
                with qc.if_test((acr[2*n+1], 1)):
                    qc.x(2*n+3)
            else:  
                with qc.if_test((acr[2*n+1], 1)):
                    qc.x(2*n+4)
    
        for o in reversed(range(distance//2+1)):
            qc.measure(2*o+1, acr[2*o])
            if (2*o) == 0:
                with qc.if_test((acr[2*o], 1)):
                    qc.z(0)
            else:
                with qc.if_test((acr[2*o], 1)):
                    qc.x(2*o-1)

#######################################################################
    return qc

def telep_CX_chain(circuit, aux_qubits, tar_qubits, creg, reset=False):

    path = [tar_qubits[0]] + aux_qubits + [tar_qubits[1]]
    distance = len(aux_qubits)

    circuit_telep = circuit.compose(CX_teleport_distance_chain(distance, creg, reset=reset), qubits = path, clbits=creg)
    return circuit_telep

def create_grid_coupling_map(n, m):
    coupling_list = []
    for i in range(n):
        for j in range(m):
            qubit = i * m + j
            # Connect to the right neighbor if it exists
            if j < m - 1:
                right_neighbor = qubit + 1
                coupling_list.append((qubit, right_neighbor))
                coupling_list.append((right_neighbor, qubit))
            # Connect to the bottom neighbor if it exists
            if i < n - 1:
                bottom_neighbor = qubit + m
                coupling_list.append((qubit, bottom_neighbor))
                coupling_list.append((bottom_neighbor, qubit))
    return coupling_list

class NumericStringParser(object):
    '''
    Most of this code comes from the fourFn.py pyparsing example

    '''

    def pushFirst(self, strg, loc, toks):
        self.exprStack.append(toks[0])

    def pushUMinus(self, strg, loc, toks):
        if toks and toks[0] == '-':
            self.exprStack.append('unary -')

    def __init__(self):
        """
        expop   :: '^'
        multop  :: '*' | '/'
        addop   :: '+' | '-'
        integer :: ['+' | '-'] '0'..'9'+
        atom    :: PI | E | real | fn '(' expr ')' | '(' expr ')'
        factor  :: atom [ expop factor ]*
        term    :: factor [ multop factor ]*
        expr    :: term [ addop term ]*
        """
        point = Literal(".")
        e = CaselessLiteral("E")
        fnumber = Combine(Word("+-" + nums, nums) +
                          Optional(point + Optional(Word(nums))) +
                          Optional(e + Word("+-" + nums, nums)))
        ident = Word(alphas, alphas + nums + "_$")
        plus = Literal("+")
        minus = Literal("-")
        mult = Literal("*")
        div = Literal("/")
        lpar = Literal("(").suppress()
        rpar = Literal(")").suppress()
        addop = plus | minus
        multop = mult | div
        expop = Literal("^")
        pi = CaselessLiteral("PI")
        expr = Forward()
        atom = ((Optional(one_of("- +")) +
                 (ident + lpar + expr + rpar | pi | e | fnumber).set_parse_action(self.pushFirst))
                | Optional(one_of("- +")) + Group(lpar + expr + rpar)
                ).set_parse_action(self.pushUMinus)
        # by defining exponentiation as "atom [ ^ factor ]..." instead of
        # "atom [ ^ atom ]...", we get right-to-left exponents, instead of left-to-right
        # that is, 2^3^2 = 2^(3^2), not (2^3)^2.
        factor = Forward()
        factor << atom + \
            ZeroOrMore((expop + factor).set_parse_action(self.pushFirst))
        term = factor + \
            ZeroOrMore((multop + factor).set_parse_action(self.pushFirst))
        expr << term + \
            ZeroOrMore((addop + term).set_parse_action(self.pushFirst))
        # addop_term = ( addop + term ).setParseAction( self.pushFirst )
        # general_term = term + ZeroOrMore( addop_term ) | OneOrMore( addop_term)
        # expr <<  general_term
        self.bnf = expr
        # map operator symbols to corresponding arithmetic operations
        epsilon = 1e-12
        self.opn = {"+": operator.add,
                    "-": operator.sub,
                    "*": operator.mul,
                    "/": operator.truediv,
                    "^": operator.pow}
        self.fn = {"sin": math.sin,
                   "cos": math.cos,
                   "tan": math.tan,
                   "exp": math.exp,
                   "abs": abs,
                   "trunc": lambda a: int(a),
                   "round": round,
                   "sgn": lambda a: abs(a) > epsilon and cmp(a, 0) or 0}

    def evaluateStack(self, s):
        op = s.pop()
        if op == 'unary -':
            return -self.evaluateStack(s)
        if op in "+-*/^":
            op2 = self.evaluateStack(s)
            op1 = self.evaluateStack(s)
            return self.opn[op](op1, op2)
        elif op == "PI":
            return math.pi  # 3.1415926535
        elif op == "E":
            return math.e  # 2.718281828
        elif op in self.fn:
            return self.fn[op](self.evaluateStack(s))
        elif op[0].isalpha():
            return 0
        else:
            return float(op)

    def eval(self, num_string, parseAll=True):
        self.exprStack = []
        results = self.bnf.parse_string(num_string, parseAll)
        val = self.evaluateStack(self.exprStack[:])
        return val

_NOISE_DEFAULTS_FALLBACK = {
    "1-q": (2.997e-08, 5.994e-08, 9e-5, 1e-4),
    "multi-q": (7.992e-08, 8.99988e-07, 5e-3),
}


class MyFakeBackend(GenericBackendV2):
    def __init__(
        self,
        num_qubits: int,
        basis_gates: list[str] | None = None,
        *,
        coupling_map: list[list[int]] | CouplingMap | None = None,
        control_flow: bool = False,
        noise_settings: dict,
        dtm: float | None = None,
        seed: int | None = None,
    ):

        self.noise_settings = noise_settings
        super().__init__(num_qubits, basis_gates,
            coupling_map=coupling_map,
            control_flow=control_flow,
            dtm=dtm,
            seed=seed)

    def _get_noise_defaults(self, name: str, num_qubits: int) -> tuple:
        if name in self.noise_settings:
            return self.noise_settings[name]
        if num_qubits == 1:
            return _NOISE_DEFAULTS_FALLBACK["1-q"]
        return _NOISE_DEFAULTS_FALLBACK["multi-q"]
    
one_qb_error = 0.0015
# one_qb_error = 1-0.9994658973232777
#two_qb_error = 1-0.9876888460161874
two_qb_error = 0.02
#mcm_error = 1-0.9652000000000001
mcm_error = 0.056
meas_error = 1-0.97425

fake_backend = IQMFakeAphrodite()

fake_cmap = fake_backend.coupling_map
noise_settings = {
    "cz": (1.00e-07, 1.400e-07, two_qb_error-0.004, two_qb_error+0.004),
    "id": (2.997e-08, 5.994e-08, 9e-5, 1e-4),
    "r": (2.997e-08, 5.994e-08, one_qb_error-0.0003, one_qb_error+0.0003),
    "measure": (6.99966e-07, 1.500054e-06, mcm_error-0.005, mcm_error+0.005),
    "delay": (None, None),
    "reset": (None, None),
}

custom_backend = MyFakeBackend(num_qubits=fake_backend.num_qubits,
    basis_gates=['id', 'delay', 'measure', 'r', 'cz'],
    coupling_map=fake_cmap,
    noise_settings=noise_settings,
    control_flow=True)


# benchmark settings, initialize benchmark and transpile with best connection coupling map
benchmark_name = "dj"
num_of_qubits = 5
#results = {}
#seed = 4301

start_point_1 = 2
end_point_1 = 4
path_1_len = 3
nsp = NumericStringParser()

Q50_CORTEX_URL = os.getenv('Q50_CORTEX_URL')

provider_q50 = IQMProvider(Q50_CORTEX_URL, quantum_computer="q50")
backend_q50 = provider_q50.get_backend()

cr = ClassicalRegister(path_1_len, name="c0") # classical register for teleportation
qr = QuantumRegister(num_of_qubits, name="q1") # quantum register with 6 qubits, 2 auxiliary qubits for teleportation

circuit = QuantumCircuit(qr)

print(f"Processing {benchmark_name} with {num_of_qubits} qubits...")
qc_algorithmic_level = get_benchmark(benchmark=benchmark_name, 
                                     level=BenchmarkLevel.NATIVEGATES, 
                                     circuit_size=num_of_qubits,
                                     target=get_target_for_gateset('ibm_eagle', num_qubits=num_of_qubits)
                                    )

qc = circuit.compose(qc_algorithmic_level, [x for x in range(num_of_qubits)])

qc.add_register(cr)

#couplings = create_grid_coupling_map(2,4)
couplings = [(1,2),(2,3),(3,4),(0,4)]
#couplings = [(0, 1), (0, 4), (0, 8), (1, 2), (1, 5), (1, 9), (4, 5), (2, 3), (2, 6), (5, 6), (3, 7), (6, 7), (6, 11), (7, 10), (8, 9), (10, 11)] #Z-grid

cmap_base = CouplingMap(couplings)
cmap_base.make_symmetric()

start_circuit_cmap = transpile(RemoveBarriers()(qc), fake_backend, 
                                           optimization_level=3, )

print("Starting circuit with base connections")
print(start_circuit_cmap.depth(),start_circuit_cmap.count_ops())

couplings.append([start_point_1, end_point_1])
cmap = CouplingMap(couplings)
cmap.make_symmetric()

cr = ClassicalRegister(path_1_len, name="cr0") # classical register for teleportation
meas = ClassicalRegister(num_of_qubits, name="meas")
qr = QuantumRegister(num_of_qubits + path_1_len, name="qr1") # quantum register with 6 qubits, 2 auxiliary qubits for teleportation

circuit = QuantumCircuit(qr)
circuit.add_register(cr)
circuit.add_register(meas)


aux_path1 = list(range(num_of_qubits, num_of_qubits + path_1_len))
aux_path2 = list(reversed(aux_path1))
print(aux_path1, aux_path2)
for _ in range(250):
    transpiled_circuit_cmap = transpile(RemoveBarriers()(qc), optimization_level=3, 
                                    basis_gates=["cx", "id", "rz", "sx", "x", "if_else", "h","measure"], 
                                    coupling_map=cmap)


    telep_num_1 = 0


    qasm_string = qasm3.dumps(transpiled_circuit_cmap)
    qasm_string = qasm_string.split("\n")
    qasm_string = qasm_string[4:]
    instructions = qasm_string.copy()
    for _ in range(len(instructions)-1):
        instr = instructions.pop(0)
        if "barrier" in instr:
            continue
        #print(instr)
        if instr.count("$") == 1:
            continue
        elif instr.count("$") == 2:
            target = []
            instr_parts = instr.split("$")
            target.append(instr_parts[1][:-2])
            target.append(instr_parts[2][:-1])
            #print(target)
            if target == [str(start_point_1), str(end_point_1)] or target == [str(end_point_1) ,str(start_point_1)]:
                telep_num_1 += 1
    if telep_num_1 == 1:
        break
print("Transpiled circuit with added best virtual connection")
print(transpiled_circuit_cmap.depth(),transpiled_circuit_cmap.count_ops())

instructions = qasm_string.copy()

path_1_uses = 0
only_path = 0
data_qubit_cnots = 0

# This loop breaks down the whole instruction set one by one, extracts the qubit numbers, gates, phases and 
# applies them to ciruit one by one back with the correct virtual cx and u gates replaced with teleported gates
for _ in range(len(instructions)-1):
    instr = instructions.pop(0)
    #print(instr)
    if "barrier" in instr:
        continue
    if instr.count("$") == 1:  #extracts qubit number from one qubit gates
        target= []
        target.append(instr.split("$")[1][:-1])
        #print(target)
    elif instr.count("$") == 2: #constructs control-target pairs for every two qubit gate
        target = []
        instr_parts = instr.split("$")
        target.append(instr_parts[1][:-2])
        target.append(instr_parts[2][:-1])
        #print(target)

    ##################################################################################################################3
    # teleported gates

    if target == [str(start_point_1), str(end_point_1)]: #check if control-target pair is the correct virtual connection
        path_1_uses += 1
        reset_path = True
        if path_1_uses == telep_num_1:
            reset_path = False
        if instr[0:2] == "cx": 
            print("Path uses: ", path_1_uses)
            if path_1_uses == telep_num_1:
                print('Teleported the last gate', target)
                circuit = telep_CX_chain(circuit, aux_path1, [int(target[0]), int(target[1])], cr, reset=False) #implement long range cx-gate
                only_path += 1
                #aux_qubits = [backend_q50.qubit_name_to_index(q) for q in ["QB50", "QB49", "QB48", "QB47", "QB41","QB33"]]
                #aux_qubits = [fake_backend.qubit_name_to_index(q) for q in ["QB19", "QB11", "QB5"]]
                aux_qubits = [backend_q50.qubit_name_to_index(q) for q in ["QB19", "QB11", "QB5"]]
            else:
                circuit.cx(int(target[0]), int(target[1]))
        else:
            phase_idx_b = instr.find("(")
            phase_idx_f = instr.find(")")
            phase = instr[phase_idx_b + 1: phase_idx_f ]
            phase = nsp.eval(phase) #evaluates the phase for u-gate from phase gate string
            circuit = telep_U(CPhaseGate(phase), circuit, aux_path1, [int(target[0]), int(target[1])], cr, reset=False) # implement control u gate

    elif target == [str(end_point_1), str(start_point_1)]: #bidirectional implementation of teleported gates
        path_1_uses += 1
        reset_path = True
        if path_1_uses == telep_num_1:
            reset_path = False
        if instr[0:2] == "cx":
            print("Path uses: ", path_1_uses)
            if path_1_uses == telep_num_1:
                print('Teleported the last gate', target)
                circuit = telep_CX_chain(circuit, aux_path2, [int(target[0]), int(target[1])], cr, reset=False)
                only_path += 1
                #aux_qubits = [backend_q50.qubit_name_to_index(q) for q in ["QB33", "QB41", "QB47", "QB48", "QB49","QB50"]]
                aux_qubits = [backend_q50.qubit_name_to_index(q) for q in ["QB5", "QB11", "QB19"]]
                #aux_qubits = [fake_backend.qubit_name_to_index(q) for q in ["QB5", "QB11", "QB19"]]
            else:
                circuit.cx(int(target[0]), int(target[1]))
        else:
            phase_idx_b = instr.find("(")
            phase_idx_f = instr.find(")")
            phase = instr[phase_idx_b + 1: phase_idx_f ]
            phase = nsp.eval(phase)
            circuit = telep_U(CPhaseGate(phase), circuit, aux_path2, [int(target[0]), int(target[1])], cr, reset=False)



    #########################################################################################################################################3
    else:    

        if instr[0:2] == "rz":
            phase_idx_b = instr.find("(")
            phase_idx_f = instr.find(")")
            phase = instr[phase_idx_b + 1: phase_idx_f ]
            #print(phase)
            # Need to use pyparsing to extract phase
            # https://stackoverflow.com/questions/2371436/evaluating-a-mathematical-expression-in-a-string
            phase = nsp.eval(phase)
            #print(phase)
            circuit.rz(phase, int(target[0]))
        elif instr[0:2] == "sx":
            circuit.sx(int(target[0]))
        elif instr[0:1] == "h":
            circuit.h(int(target[0]))
        elif instr[0:1] == "x":
            circuit.x(int(target[0]))
        elif instr[0:2] == "cx":
            data_qubit_cnots += 1
            circuit.cx(int(target[0]), int(target[1]))
        elif instr[0:2] == "cp":
            phase_idx_b = instr.find("(")
            phase_idx_f = instr.find(")")
            phase = instr[phase_idx_b + 1: phase_idx_f ]
            phase = nsp.eval(phase)
            circuit.cp(phase, int(target[0]), int(target[1]))
        elif "measure" in instr:
            meas_idx_b = instr.find("[")
            meas_idx_f = instr.find("]")
            meas_idx = instr[meas_idx_b + 1: meas_idx_f]
            #print((int(target[0]), meas[int(meas_idx)]))
            circuit.measure(int(target[0]), meas[int(meas_idx)])
        else:
            print("FAIL!!!")
            print(instr)
            break

print("Teleported cirtuit depth and gates:")
print(circuit.depth(), circuit.count_ops())
print("CNOTs between data qubits: ", data_qubit_cnots)
print("Path 1 teleportations: ", path_1_uses)
print('Teleported gate: ', only_path)


if only_path == 0:
    #qubit_map = [backend_q50.qubit_name_to_index(q) for q in ["QB20", "QB28", "QB36", "QB44", "QB19", "QB27", "QB35", "QB43", "QB21", "QB29", "QB34", "QB42","QB50", "QB49", "QB48", "QB47", "QB41","QB33"]] #add correct qubits here
    qubit_map = [backend_q50.qubit_name_to_index(q) for q in ["QB13", "QB7", "QB20", "QB12", "QB6", "QB19", "QB11", "QB5"]] #add correct qubits here
if only_path == 1:
    #qubit_map = [backend_q50.qubit_name_to_index(q) for q in ["QB20", "QB28", "QB36", "QB44", "QB19", "QB27", "QB35", "QB43", "QB21", "QB29", "QB34", "QB42"]]+aux_qubits #add correct qubits here
    qubit_map = [backend_q50.qubit_name_to_index(q) for q in ["QB13", "QB7", "QB20", "QB12", "QB6"]]+aux_qubits
shots = 10000

transpiled_final_circuit = transpile(RemoveBarriers()(circuit), backend=backend_q50, initial_layout=qubit_map, optimization_level=3)

print("Transpiled Final circuit depth and gates:")
print(transpiled_final_circuit.depth(), transpiled_final_circuit.count_ops())
with open('telep_circuit.qpy', 'wb') as fd:
    qpy.dump(transpiled_final_circuit, fd)
#sampler = FiQCISampler(backend_q50, mitigation_level=1, calibration_shots=2000, calibration_file="calibration.json")
job = backend_q50.run(transpiled_final_circuit, shots=shots)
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

"""
if path_1_uses == 0:
    print("No teleportation, using IQMFakeAphrodite backend")
    aux_qubits = [fake_backend.qubit_name_to_index(q) for q in ["QB19", "QB11", "QB5"]]
    #qubit_map = [fake_backend.qubit_name_to_index(q) for q in ["QB20", "QB28", "QB36", "QB44", "QB19", "QB27", "QB35", "QB43", "QB21", "QB29", "QB34", "QB42"]]+aux_qubits
    qubit_map = [fake_backend.qubit_name_to_index(q) for q in ["QB13", "QB7", "QB20", "QB12", "QB6"]]+aux_qubits
    transpile_iqm_basis = transpile(RemoveBarriers()(circuit), fake_backend, 
                                           optimization_level=1, initial_layout=qubit_map)
    print("Teleported circuit depth and gates in IQM basis, FakeBackend")
    print(transpile_iqm_basis.depth(), transpile_iqm_basis.count_ops())
    with open('telep_circuit_sim.qpy', 'wb') as fd:
        qpy.dump(transpile_iqm_basis, fd)
    dj = [x for x in range(num_of_qubits-1)]
else:
    print("Teleportation used, using Custom backend")
    qubit_map = [fake_backend.qubit_name_to_index(q) for q in ["QB13", "QB7","QB20", "QB12", "QB6"]]+aux_qubits
    print(qubit_map)
    transpile_iqm_basis = transpile(RemoveBarriers()(circuit), custom_backend, 
                                    optimization_level=1, initial_layout=qubit_map)
    print("Teleported circuit depth and gates in IQM basis, CustomBackend")
    print(transpile_iqm_basis.depth(), transpile_iqm_basis.count_ops())
    with open('telep_circuit_sim.qpy', 'wb') as fd:
        qpy.dump(transpile_iqm_basis, fd)
    dj = [x for x in range(path_1_len, path_1_len+num_of_qubits-1)]
sim = AerSimulator()
sampler = FiQCISampler(custom_backend, mitigation_level=1, calibration_shots=2000, calibration_file="calibration.json")
job = sim.run(transpile_iqm_basis, shots=10000)
results = job.result()
clean_counts = marginal_counts(results.get_counts(), indices=dj)
print(clean_counts)
"""