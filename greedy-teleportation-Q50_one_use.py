from __future__ import division
from mqt.bench import get_benchmark, BenchmarkLevel
from mqt.bench.targets import get_target_for_gateset
from qiskit import QuantumCircuit, ClassicalRegister, QuantumRegister
from qiskit_aer import AerSimulator
from qiskit.providers.fake_provider import GenericBackendV2
from qiskit.transpiler import CouplingMap
from qiskit import transpile, qpy
from qiskit.transpiler.passes import RemoveBarriers
from qiskit import qasm3
from qiskit.result import marginal_counts
from iqm.qiskit_iqm import IQMProvider
from pyparsing import (Literal, CaselessLiteral, Word, Combine, Group, Optional,
                       ZeroOrMore, Forward, nums, alphas, one_of)
import math
import operator
from qiskit.providers.fake_provider import GenericBackendV2
from iqm.qiskit_iqm import IQMFakeAphrodite
from fiqci.ems import FiQCISampler
from itertools import chain, combinations
from tqdm import tqdm
from collections import Counter, deque
from qiskit.converters import circuit_to_dag
import networkx as nx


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

def all_combinations(virtual_connections):
    """
    Generates all possible combinations of the given virtual connections while ensuring 
    that no two connections in the combination share the same start or end qubit.

    Args:
        virtual_connections: list of tuple - List of virtual connections as qubit pairs.

    Returns:
        generator: Yields all valid combinations of virtual connections.
    """
    def is_valid_combination(comb):
        """Checks if a combination of connections does not have any repeated qubit indices."""
        used_qubits = set()
        for q1, q2 in comb:
            if q1 in used_qubits or q2 in used_qubits:
                return False
            used_qubits.update([q1, q2])
        return True

    # Generate all possible combinations of connections
    all_combs = chain.from_iterable(combinations(virtual_connections, r) for r in range(len(virtual_connections) + 1))
    
    # Filter out invalid combinations where connections share a start or end qubit
    valid_combs = filter(is_valid_combination, all_combs)
    
    return valid_combs

def count_layers_with_two_qubit_gates(dag):
    layers_with_two_qubit_gates = 0
    for layer in dag.layers():
        layer_has_two_qubit_gate = False
        for node in layer["graph"].op_nodes():
            if node.name == "cx":  # Check if this is a 2-qubit gate (like 'cx')
                layer_has_two_qubit_gate = True
                break  # No need to check other gates in this layer
        if layer_has_two_qubit_gate:
            layers_with_two_qubit_gates += 1
    return layers_with_two_qubit_gates

def select_necessary_connections(qc, virtual_connections, num_nearby=2):
    """
    Filters the pool of possible connections based on which qubit pairs actually interact in the quantum circuit.
    Ensures only one of (q1, q2) or (q2, q1) is included in the final output.
    
    Args:
        qc: QuantumCircuit - The quantum circuit being analyzed.
        virtual_connections: list of tuple - The input pool of virtual connections.
        num_nearby: int - Number of nearby connections to return if no required connections are found.
    
    Returns:
        filtered_connections: list of tuple - The subset of connections from the input pool that are necessary or nearby.
    """
    decomposed_circuit = transpile(qc, basis_gates=["cx", "id", "rz", "sx", "x"])
    dag = circuit_to_dag(decomposed_circuit)
    required_qubit_pairs = []

    # Extract necessary connections from the circuit (for CNOT gates)
    for node in dag.op_nodes():
        if node.name == "cx":  # Focus on 2-qubit CNOT gates
            qubit_indices = tuple(sorted([qc.find_bit(q)[0] for q in node.qargs]))  # Extract qubit indices properly
            required_qubit_pairs.append(qubit_indices)

    # Count occurrences of each required qubit pair to avoid overused connections
    pair_counts = Counter(required_qubit_pairs)
    required_qubit_pairs = {pair for pair, count in pair_counts.items() if count <= 2}  # Filter connections used more than twice

    # Filter only the connections that are explicitly needed for CNOTs
    filtered_connections = [conn for conn in virtual_connections if tuple(sorted(conn)) in required_qubit_pairs]

    if not filtered_connections:
        # If no direct connections are found, select "nearby" connections
        used_qubits = {idx for pair in required_qubit_pairs for idx in pair}

        # Handle empty `used_qubits`
        if not used_qubits:
            print("No used qubits found. Returning the first 'num_nearby' virtual connections.")
            return virtual_connections[:num_nearby]

        connection_distances = []
        for conn in virtual_connections:
            distance = min(abs(conn[0] - q) + abs(conn[1] - q) for q in used_qubits)
            connection_distances.append((distance, conn))

        # Sort connections by distance (shortest distance first)
        connection_distances.sort(key=lambda x: x[0])
        print(connection_distances)

        # Select the top 'num_nearby' nearby connections
        filtered_connections = [conn for _, conn in connection_distances[:num_nearby]]

    # Ensure only one of (q1, q2) or (q2, q1) is included in the final output
    unique_connections = set()
    final_connections = []
    for conn in filtered_connections:
        sorted_conn = tuple(sorted(conn))
        if sorted_conn not in unique_connections:
            unique_connections.add(sorted_conn)
            final_connections.append(conn)

    return final_connections

def greedy_optimization_with_multiple_costs(qc, virtual_connections, couplings, QUBIT_NUMBER, num_trials=5, depth_weight_singlequbit=0.5, depth_weight_twoqubit=1, cx_weight=1.0,virtual_cx_weight=0.5, depth_correction_factor=1.0):
    backend = AerSimulator()
    virtual_connections = [conn for conn in virtual_connections if conn[0] < QUBIT_NUMBER and conn[1] < QUBIT_NUMBER]
  
    # Filter the virtual connections to only include the necessary ones
    necessary_connections =  select_necessary_connections(qc, virtual_connections,num_nearby=2)
    print(necessary_connections)
  
    base_couplings = couplings
    cmap_base = CouplingMap(base_couplings)
    cmap_base.make_symmetric()

    # base_couplings = [[i, i + 1] for i in range(QUBIT_NUMBER + 1)]
    # cmap_base = CouplingMap(base_couplings)
    # cmap_base.make_symmetric()
    
    best_connections = []
    layers_with_virtual_two_qubit_gates_best = 0
    best_seed = None  # To track the best transpilation seed
    
    seed = np.random.randint(10000)
    transpiled_circuit = transpile(qc, backend, layout_method='trivial', routing_method='sabre', optimization_level=3, basis_gates=["cx", "rz", "sx", "x"], coupling_map=cmap_base, seed_transpiler=seed)
    current_best_depth = transpiled_circuit.depth()
    
    dag = circuit_to_dag(transpiled_circuit)
    layers_with_two_qubit_gates = count_layers_with_two_qubit_gates(dag)
    
    best_total_depth_cost = (depth_weight_singlequbit * (current_best_depth - layers_with_two_qubit_gates) + 
        depth_weight_twoqubit * layers_with_two_qubit_gates)
    
    current_best_cx_count = transpiled_circuit.count_ops().get("cx", 0)
    best_total_cx_cost = cx_weight * current_best_cx_count
    

    for virtual_subset in tqdm(all_combinations(necessary_connections)):
        for trial in range(num_trials):
            seed = np.random.randint(10000)  # Generate a random seed for this transpilation
            new_couplings = base_couplings + [list(conn) for conn in virtual_subset]
            cmap_virtual = CouplingMap(new_couplings)
            cmap_virtual.make_symmetric()

            transpiled_circuit = transpile(qc, backend, layout_method='trivial', routing_method='sabre', 
                                           optimization_level=3, basis_gates=["cx", "id", "rz", "sx", "x", "if_else"], 
                                           coupling_map=cmap_virtual, seed_transpiler=seed)
            
            new_depth = transpiled_circuit.depth()
            new_cx_count = transpiled_circuit.count_ops().get("cx", 0)
            
            qasm_string = qasm3.dumps(transpiled_circuit)
            num_of_virtual_cnots = sum(
                qasm_string.count(f"cx ${conn[0]}, ${conn[1]};") + qasm_string.count(f"cx ${conn[1]}, ${conn[0]};")
                for conn in virtual_subset
            )

            dag = circuit_to_dag(transpiled_circuit)
            layers_with_two_qubit_gates = 0
            layers_with_virtual_two_qubit_gates = 0

            for layer in dag.layers():
                layer_has_two_qubit_gate = False
                layer_has_virtual_two_qubit_gate = False
                
                for node in layer["graph"].op_nodes():
                    if node.name == "cx":
                        layer_has_two_qubit_gate = True
                        qubits = tuple(q._index for q in node.qargs)
                        if qubits in virtual_subset or qubits[::-1] in virtual_subset:
                            layer_has_virtual_two_qubit_gate = True
                
                if layer_has_two_qubit_gate:
                    layers_with_two_qubit_gates += 1
                if layer_has_virtual_two_qubit_gate:
                    layers_with_virtual_two_qubit_gates += 1

            depth_cost = (
                depth_weight_singlequbit * (new_depth - layers_with_two_qubit_gates) + 
                depth_weight_twoqubit * (layers_with_two_qubit_gates - layers_with_virtual_two_qubit_gates) + 
                layers_with_virtual_two_qubit_gates * (depth_correction_factor)
            )
            
            Ncnotweight = cx_weight ** (new_cx_count - num_of_virtual_cnots)
            cx_cost = 1 - Ncnotweight * (virtual_cx_weight ** num_of_virtual_cnots)

            if depth_cost < best_total_depth_cost and cx_cost < best_total_cx_cost: 
                best_connections = list(virtual_subset)
                best_total_depth_cost = depth_cost
                best_total_cx_cost = cx_cost
                current_best_depth = new_depth
                current_best_cx_count = new_cx_count
                layers_with_virtual_two_qubit_gates_best = layers_with_virtual_two_qubit_gates
                best_seed = seed  # Update the best seed

    final_cmap = CouplingMap(base_couplings + [list(conn) for conn in best_connections])
    final_cmap.make_symmetric()
    
    final_circuit = transpile(qc, backend, layout_method= 'trivial', routing_method='sabre', optimization_level=3, 
                              basis_gates=["cx", "rz", "sx", "x"], coupling_map=final_cmap, seed_transpiler=best_seed)
    final_virtual_cx_count = sum(qasm3.dumps(final_circuit).count(f"cx ${conn[0]}, ${conn[1]};") + qasm3.dumps(final_circuit).count(f"cx ${conn[1]}, ${conn[0]};")for conn in best_connections)
    print("final_connections: " ,best_connections)
    print("final_depth: ", final_circuit.depth())
    print("final_cx_count: ", final_circuit.count_ops().get("cx", 0))
    print("final_virtual_cx_count:", final_virtual_cx_count)
    print("best_total_depth_cost: ", best_total_depth_cost)
    print("best_total_cx_cost:", best_total_cx_cost)
    print("layers_with_virtual_two_qubit_gates_best:", layers_with_virtual_two_qubit_gates_best)
    print("layers_with_two_qubit_gates: ", layers_with_two_qubit_gates)
    print("best_seed: ", best_seed)  # Return the seed corresponding to the best transpilation
    return best_connections, best_seed

def shortest_ancilla_path(coupling_map, best_connection, data_qubits, ancilla_qubits):
    """
    Find the shortest path between control and target using only ancilla
    qubits as intermediate nodes.

    Returns:
        List of qubits in the path, or None if no path exists.
    """

    # Build adjacency list
    graph = nx.Graph()
    graph.add_edges_from(coupling_map)
    con, tar = best_connection[0]
    control = data_qubits[con]
    target = data_qubits[tar]
    # Allowed nodes for traversal
    allowed = set(ancilla_qubits)
    allowed.add(control)
    allowed.add(target)

    # BFS
    queue = deque([(control, [control])])
    visited = {control}

    while queue:
        node, path = queue.popleft()

        if node == target:
            return path[1:-1]

        for neighbor in graph.neighbors(node):
            if neighbor not in visited:

                if neighbor != target and neighbor not in allowed:
                    continue

                visited.add(neighbor)
                queue.append((neighbor, path + [neighbor]))

    return None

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
num_of_qubits = 8
virtual_connection = [(4,7), (4,6), (5,7)]
cx_weight2 = 1 - (7.87 * 10**-3)
virtual_cx_weight1 = 1 - (7.87 * 10**-3)#((1 - 2.6 * 10**-2)**15) * ((1 - 7.87 * 10**-3)**16)
cx_weight1 = 1 - (7.87*10**-3)
virtual_cx_weight2 = 1 - 10*(7.87*10**-3)#((1 - 2.6 * 10**-2)**15) * ((1 - 7.87 * 10**-3)**16)
depth_correction_factor = 1  # This was set to 1 for the algo to find usable paths more easily, default value used is 2.65 
n = 2 #grid params nxm
m = 4 #grid params nxm
#results = {}
#seed = 4301

nsp = NumericStringParser()
"""
Q50_CORTEX_URL = os.getenv('Q50_CORTEX_URL')

provider_q50 = IQMProvider(Q50_CORTEX_URL, quantum_computer="q50")
backend_q50 = provider_q50.get_backend()
"""
 # classical register for teleportation
qr = QuantumRegister(num_of_qubits, name="q1") # quantum register with 6 qubits, 2 auxiliary qubits for teleportation

circuit = QuantumCircuit(qr)

print(f"Processing {benchmark_name} with {num_of_qubits} qubits...")
qc_algorithmic_level = get_benchmark(benchmark=benchmark_name, 
                                     level=BenchmarkLevel.NATIVEGATES, 
                                     circuit_size=num_of_qubits,
                                     target=get_target_for_gateset('ibm_eagle', num_qubits=num_of_qubits)
                                    )

qc = circuit.compose(qc_algorithmic_level, [x for x in range(num_of_qubits)])

couplings = create_grid_coupling_map(n,m)

best_connection, best_seed = greedy_optimization_with_multiple_costs(qc, virtual_connections=virtual_connection, QUBIT_NUMBER=num_of_qubits,num_trials=250, couplings=couplings, depth_weight_singlequbit=0.5, depth_weight_twoqubit=1, cx_weight=cx_weight1, virtual_cx_weight=virtual_cx_weight1, depth_correction_factor=depth_correction_factor)
#best_connection = [(4,7)]
if best_connection:

    # start by defining the usable ancilla qubits based on the best connection
    device_map = fake_backend.coupling_map
    data_qubits = [fake_backend.qubit_name_to_index(q) for q in ["QB29", "QB21", "QB13", "QB7", "QB28", "QB20", "QB12", "QB6"]]
    ancilla_qubits = [fake_backend.qubit_name_to_index(q) for q in ["QB27", "QB19", "QB11", "QB5"]]
    usable_aux_path = shortest_ancilla_path(coupling_map=device_map, best_connection=best_connection, data_qubits=data_qubits, ancilla_qubits=ancilla_qubits)
    print("Ancilla qubits: ", usable_aux_path)


    # define the high level circuit teleportation path
    start_point_1 = best_connection[0][0]
    end_point_1 = best_connection[0][1]
    path_1_len = len(usable_aux_path) #This only calculates correctly if virtual connection is straight line
    print('ancilla path found: ',best_connection, "Distance:", path_1_len)

    cr = ClassicalRegister(path_1_len, name="c0")
    qc.add_register(cr)

    couplings.append([start_point_1, end_point_1])
    cmap = CouplingMap(couplings)
    cmap.make_symmetric()

    start_circuit_cmap = transpile(RemoveBarriers()(qc), fake_backend, 
                                           optimization_level=3, initial_layout=data_qubits)
    print("Starting circuit with base connections")
    print(start_circuit_cmap.depth(),start_circuit_cmap.count_ops())

    for _ in range(250):
        transpiled_circuit_cmap = transpile(RemoveBarriers()(qc), optimization_level=3, 
                                            basis_gates=["cx", "id", "rz", "sx", "x", "if_else", "h","measure"], 
                                            coupling_map=cmap)

        cr = ClassicalRegister(path_1_len, name="cr0") # classical register for teleportation
        meas = ClassicalRegister(num_of_qubits, name="meas")
        qr = QuantumRegister(num_of_qubits + path_1_len, name="qr1") # quantum register with 6 qubits, 2 auxiliary qubits for teleportation

        circuit = QuantumCircuit(qr)
        circuit.add_register(cr)
        circuit.add_register(meas)


        aux_path1 = list(range(num_of_qubits, num_of_qubits + path_1_len))
        aux_path2 = list(reversed(aux_path1))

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
            print("found ", target)
            path_1_uses += 1
            reset_path = True
            if path_1_uses == telep_num_1:
                reset_path = False
            if instr[0:2] == "cx": 
                if path_1_uses == telep_num_1:
                    print("Found teleportation target", target)
                    circuit = telep_CX_chain(circuit, aux_path1, [int(target[0]), int(target[1])], cr, reset=False) #implement long range cx-gate
                else:
                    circuit.cx(int(target[0]), int(target[1]))
            else:
                phase_idx_b = instr.find("(")
                phase_idx_f = instr.find(")")
                phase = instr[phase_idx_b + 1: phase_idx_f ]
                phase = nsp.eval(phase) #evaluates the phase for u-gate from phase gate string
                circuit = telep_U(CPhaseGate(phase), circuit, aux_path1, [int(target[0]), int(target[1])], cr, reset=False) # implement control u gate

        elif target == [str(end_point_1), str(start_point_1)]: #bidirectional implementation of teleported gates
            print("found ", target)
            path_1_uses += 1
            reset_path = True
            if path_1_uses == telep_num_1:
                reset_path = False
            if instr[0:2] == "cx":
                if path_1_uses == telep_num_1:
                    print("Found teleportation target", target)
                    circuit = telep_CX_chain(circuit, aux_path2, [int(target[0]), int(target[1])], cr, reset=False) #implement long range cx-gate
                    #usable_aux_path = usable_aux_path[::-1]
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
    qubit_map = data_qubits + usable_aux_path
    print(qubit_map)


    transpile_iqm_basis = transpile(RemoveBarriers()(circuit), custom_backend, 
                                           optimization_level=3, initial_layout=qubit_map)
    print("Teleported circuit depth and gates in IQM basis, CustomBackend")
    print(transpile_iqm_basis.depth(), transpile_iqm_basis.count_ops())
    dj = [x for x in range(path_1_len, path_1_len+num_of_qubits-1)]

else:
    print("No teleportation, tranpiling the original circuit")
    cmap_base = CouplingMap(couplings)
    cmap_base.make_symmetric()
    circuit = transpile(RemoveBarriers()(qc), optimization_level=3, 
                                        basis_gates=["cx", "id", "rz", "sx", "x", "if_else", "h","measure"], 
                                        coupling_map=cmap_base)
    qubit_map = [fake_backend.qubit_name_to_index(q) for q in ["QB29", "QB21", "QB13", "QB7", "QB28", "QB20", "QB12", "QB6"]]

    transpile_iqm_basis = transpile(RemoveBarriers()(circuit), custom_backend, 
                                           optimization_level=3)
    print("Teleported circuit depth and gates in IQM basis, CustomBackend")
    print(transpile_iqm_basis.depth(), transpile_iqm_basis.count_ops())
    dj = [x for x in range(num_of_qubits-1)]
"""
#Q50 backend access

shots = 10000

transpiled_final_circuit = transpile(RemoveBarriers()(circuit), backend=backend_q50, initial_layout=qubit_map, optimization_level=3)
print("Final circuit depth and gates in IQM basis, Q50")
print(transpiled_final_circuit.depth(), transpiled_final_circuit.count_ops())
with open('greedy_telep_circuit.qpy', 'wb') as fd:
    qpy.dump(transpiled_final_circuit, fd)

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
#sampler = FiQCISampler(custom_backend, mitigation_level=1, calibration_shots=2000, calibration_file="calibration.json")
simulation = AerSimulator()
job = simulation.run(transpile_iqm_basis, shots=10000)
results = job.result()
clean_counts = marginal_counts(results.get_counts(), indices=dj)
print("simulation done!")
print(clean_counts)
