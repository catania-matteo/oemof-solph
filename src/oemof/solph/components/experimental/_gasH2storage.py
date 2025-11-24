# -*- coding: utf-8 -*-
"""
Created on Tue Oct 31 11:51:41 2023

@author: Matteo Catania
"""

#from oemof.solph import Investment
from oemof.solph._plumbing import sequence as solph_sequence


#from oemof.solph.network import Bus, Transformer
#from oemof.solph.plumbing import sequence



from oemof.network import network as on
from oemof.tools import debugging
from pyomo.core import Binary
from pyomo.core import Set
from pyomo.core import Var
from pyomo.core.base.block import ScalarBlock
from pyomo.environ import BuildAction
from pyomo.environ import Constraint

from pyomo.core import Reals


class GasH2Storage(on.Transformer):


    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.nominal_capacity = kwargs.get('nominal_capacity')
        self.nominal_input_capacity_ratio = kwargs.get(
            'nominal_input_capacity_ratio', None)
        self.nominal_output_capacity_ratio = kwargs.get(
            'nominal_output_capacity_ratio', None)
        self.initial_capacity = kwargs.get('initial_capacity')
        self.capacity_loss = solph_sequence(kwargs.get('capacity_loss', 0))
        self.inflow_conversion_factor = solph_sequence(
            kwargs.get(
                'inflow_conversion_factor', 1))
        self.outflow_conversion_factor = solph_sequence(
            kwargs.get(
                'outflow_conversion_factor', 1))
        self.capacity_max = solph_sequence(kwargs.get('capacity_max', 1))
        self.capacity_min = solph_sequence(kwargs.get('capacity_min', 0))
        #self.investment = kwargs.get('investment')

        
        self.conversion_factors = {
            k: solph_sequence(v)
            for k, v in kwargs.get('conversion_factors', {}).items()}

        missing_conversion_factor_keys = (
            (set(self.outputs) | set(self.inputs)) -
            set(self.conversion_factors))

        for cf in missing_conversion_factor_keys:
            self.conversion_factors[cf] = solph_sequence(1)
        
            
        
        
        self.nominal_capacity_comp2 = kwargs.get('nominal_capacity_comp2')
        self.nominal_input_capacity_ratio_comp2 = kwargs.get(
            'nominal_input_capacity_ratio_comp2', None)
        self.nominal_output_capacity_ratio_comp2 = kwargs.get(
            'nominal_output_capacity_ratio_comp2', None)
        self.initial_capacity_comp2 = kwargs.get('initial_capacity_comp2')
        self.capacity_loss_comp2 = solph_sequence(kwargs.get('capacity_loss_comp2', 0))
        self.inflow_conversion_factor_comp2 = solph_sequence(
            kwargs.get(
                'inflow_conversion_factor_comp2', 1))
        self.outflow_conversion_factor_comp2 = solph_sequence(
            kwargs.get(
                'outflow_conversion_factor_comp2', 1))
        self.capacity_max_comp2 = solph_sequence(kwargs.get('capacity_max_comp2', 1))
        self.capacity_min_comp2 = solph_sequence(kwargs.get('capacity_min_comp2', 0))
        #self.investment_comp2 = kwargs.get('investment_comp2')

        
        self.conversion_factors_comp2 = {
            k: solph_sequence(v)
            for k, v in kwargs.get('conversion_factors_comp2', {}).items()}

        missing_conversion_factor_keys_comp2 = (
            (set(self.outputs) | set(self.inputs)) -
            set(self.conversion_factors_comp2))

        for cf in missing_conversion_factor_keys_comp2:
            self.conversion_factors_comp2[cf] = solph_sequence(1)
        
  
        
        self.total_capacity=kwargs.get('total_capacity')
    
  
    
        #self._set_flows()

    
    
    def constraint_group(self):
        return GasH2StorageBlock

class GasH2StorageBlock(ScalarBlock):

    CONSTRAINT_GROUP = True

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)

    def _create(self, group=None):

        if group is None:
            return None

        m = self.parent_block()
        
        # in_flows = {n: [i for i in n.inputs] for n in group}
        # out_flows = {n: [o for o in n.outputs] for n in group}
        
        
        in_flows_gas={}
        in_flows_h2={}
        out_flows_gas={}
        out_flows_h2={}
        
        for n in group:
            for i in n.inputs:
                print(i)
                if any(substring in str(i) for substring in ['gas']):
                    in_flows_gas[n]= i
                else:
                    in_flows_h2[n]= i
                    
        for n in group:
            for i in n.outputs:
                if any(substring in str(i) for substring in ['gas']):
                    out_flows_gas[n]= i
                else:
                    out_flows_h2[n]= i
             
             
        
    
             
        
        self.MULTISTORAGES = Set(initialize=[n for n in group])
        
        

        def _storage_capacity_bound_rule(block, n, t):

            bounds = (n.nominal_capacity * n.capacity_min[t],
                      n.nominal_capacity * n.capacity_max[t])
            return bounds
        self.storage_content = Var(self.MULTISTORAGES, m.TIMESTEPS2,
                            bounds=_storage_capacity_bound_rule)
        
        
        
        def _storage_capacity_bound_rule_comp2(block, n, t):

            bounds = (n.nominal_capacity_comp2 * n.capacity_min_comp2[t],
                      n.nominal_capacity_comp2 * n.capacity_max_comp2[t])
            return bounds
        self.storage_content_comp2 = Var(self.MULTISTORAGES, m.TIMESTEPS2,
                            bounds=_storage_capacity_bound_rule_comp2)
        

        # set the initial capacity of the storage
        for n in group:
            if n.initial_capacity is not None:
                self.storage_content[n, m.TIMESTEPS2[1]] = (n.initial_capacity *
                                                     n.nominal_capacity)
                self.storage_content[n, m.TIMESTEPS2[1]].fix()
                
                self.storage_content_comp2[n, m.TIMESTEPS2[1]] = (n.initial_capacity_comp2 *
                                                     n.nominal_capacity_comp2)
                self.storage_content_comp2[n, m.TIMESTEPS2[1]].fix()

        
        # # storage balance constraint
        # def _storage_balance_rule(block, n, p, t):
        #     """Rule definition for the storage balance of every storage n and
        #     timestep t
        #     """

        #     expr = 0
        #     expr += block.capacity[n, t]
        #     expr += - block.capacity[n, m.previous_timesteps[t]] * (
        #         1 - n.capacity_loss[t])
        #     expr += ((- m.flow[in_flows_gas[n], n, t] *
        #              n.inflow_conversion_factor[t])) * m.timeincrement[t]
        #     expr += ((m.flow[n, out_flows_gas[n], t] /
        #              n.outflow_conversion_factor[t])) * m.timeincrement[t]
        #     return expr == 0
        # self.balance = Constraint(self.MULTISTORAGES, m.TIMESTEPS2,
        #                           rule=_storage_balance_rule)
        
        
        
        
        
        # def _storage_balance_rule_comp2(block, n, t):
        #     """Rule definition for the storage balance of every storage n and
        #     timestep t
        #     """

        #     expr = 0
        #     expr += block.capacity_comp2[n, t]
        #     expr += - block.capacity_comp2[n, m.previous_timesteps[t]] * (
        #         1 - n.capacity_loss_comp2[t])
        #     expr += ((- m.flow[in_flows_h2[n], n, t] *
        #              n.inflow_conversion_factor_comp2[t])) * m.timeincrement[t]
        #     expr += ((m.flow[n, out_flows_h2[n], t] /
        #              n.outflow_conversion_factor_comp2[t])) * m.timeincrement[t]
        #     return expr == 0
        # self.balance_comp2 = Constraint(self.MULTISTORAGES, m.TIMESTEPS,
        #                           rule=_storage_balance_rule_comp2)
        
        
        
        
        
        
        self.delta_storage_content = Var(self.MULTISTORAGES, m.PERIODS, within=Reals)

        def _store_opex_rule(block, n, p):
            return self.delta_storage_content[n, p] == block.storage_content[n, (p*8760 + 8759)] - block.storage_content[n,p*8760]

        self.store_opex_constraint = Constraint(self.MULTISTORAGES,m.PERIODS, rule=_store_opex_rule)
        
        
        self.delta_storage_content_comp2 = Var(self.MULTISTORAGES, m.PERIODS, within=Reals)

        def _store_opex_rule_comp2(block, n, p):
            return self.delta_storage_content_comp2[n, p] == block.storage_content_comp2[n, (p*8760 + 8759)] - block.storage_content_comp2[n,p*8760]

        self.store_opex_constraint_comp2 = Constraint(self.MULTISTORAGES,m.PERIODS, rule=_store_opex_rule_comp2)
        
        
        
        
        
        
        
        
        def _storage_balance_rule(block, n, p, t):
                """
                Rule definition for the storage balance of every storage n
                for every time step but the first.
                """
                t1 = m.clustering_matrix[t]
                
                             
                if t % 8760 == 0 :
                    
                    expr = 0
                    expr += block.storage_content[n, t]
                    
                    #expr += self.delta_storage_content[n, p-1]
                    
                    expr += (
                        -block.storage_content[n, t - 1]
                        * (1 - n.capacity_loss[t1]) 
                    )
                    # expr += (
                    #     n.fixed_losses_relative[t1]
                    #     * self.total[n, p]
                        
                    # )
                    #expr += n.fixed_losses_absolute[t1] 
                                       
                    expr += ((- m.flow[in_flows_gas[n], n, p, t1] *
                             n.inflow_conversion_factor[t1]))
                    expr += ((m.flow[n, out_flows_gas[n],p , t1] /
                             n.outflow_conversion_factor[t1]))
                    
                    return expr == (self.delta_storage_content[n, p-1] * (m.delta_year_periods-1))
                 
                else:
                   expr = 0
                   expr += block.storage_content[n, t]
                   
                   expr += (
                       -block.storage_content[n, t - 1]
                       * (1 - n.capacity_loss[t1]) 
                   )
                   # expr += (
                   #     n.fixed_losses_relative[t1]
                   #     * self.total[n, p]
                       
                   # )
                   # expr += n.fixed_losses_absolute[t1] 
                   expr += ((- m.flow[in_flows_gas[n], n, p, t1] *
                            n.inflow_conversion_factor[t1]))
                   expr += ((m.flow[n, out_flows_gas[n], p, t1] /
                            n.outflow_conversion_factor[t1]))
                 
                   return expr == 0
                   
                
        
        reduced_periods_timesteps_mod = [(p, t) for (p, t) in m.TIMEINDEX2 if t > 0]
 
        self.balance = Constraint(
                self.MULTISTORAGES,
                reduced_periods_timesteps_mod,
                rule=_storage_balance_rule,
            )
        
        
        def _storage_balance_rule_comp2(block, n, p, t):
                """
                Rule definition for the storage balance of every storage n
                for every time step but the first.
                """
                t1 = m.clustering_matrix[t]
                
                             
                if t % 8760 == 0 :
                    
                    expr = 0
                    expr += block.storage_content_comp2[n, t]
                    
                    #expr += self.delta_storage_content[n, p-1]
                    
                    expr += (
                        -block.storage_content_comp2[n, t - 1]
                        * (1 - n.capacity_loss[t1]) 
                    )
                    
                    
                    
                    
                    # expr += (
                    #     n.fixed_losses_relative[t1]
                    #     * self.total[n, p]
                        
                    # )
                    #expr += n.fixed_losses_absolute[t1] 
                                       
                    expr += ((- m.flow[in_flows_h2[n], n,p , t1] *
                             n.inflow_conversion_factor[t1]))
                    expr += ((m.flow[n, out_flows_h2[n],p , t1] /
                             n.outflow_conversion_factor[t1]))
                    
                    return expr == (self.delta_storage_content_comp2[n, p-1] * (m.delta_year_periods-1))
                 
                else:
                   expr = 0
                   expr += block.storage_content_comp2[n, t]
                   
                   expr += (
                        -block.storage_content_comp2[n, t - 1]
                        * (1 - n.capacity_loss[t1]) 
                    )
                   
                   
                   
                   # expr += (
                   #     n.fixed_losses_relative[t1]
                   #     * self.total[n, p]
                       
                   # )
                   # expr += n.fixed_losses_absolute[t1] 
                   expr += ((- m.flow[in_flows_h2[n], n, p, t1] *
                            n.inflow_conversion_factor_comp2[t1]))
                   expr += ((m.flow[n, out_flows_h2[n], p, t1] /
                            n.outflow_conversion_factor_comp2[t1]))
                 
                   return expr == 0
                   
                
        
        reduced_periods_timesteps_mod = [(p, t) for (p, t) in m.TIMEINDEX2 if t > 0]
 
        self.balance_comp2 = Constraint(
                self.MULTISTORAGES,
                reduced_periods_timesteps_mod,
                rule=_storage_balance_rule_comp2,
            )
        
        
        
      
        
        
        def _storage_balance_rule_overall(block, n,p , t):
            """Rule definition for the storage balance of every storage n and
            timestep t
            """

            expr = 0
            expr += block.storage_content[n, t]
            expr += block.storage_content_comp2[n, t]
            return expr <= n.total_capacity
        self.balance_overall = Constraint(self.MULTISTORAGES, m.TIMEINDEX2,
                                  rule=_storage_balance_rule_overall)
        
        
        
        
        
              
