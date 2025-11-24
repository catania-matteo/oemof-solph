# -*- coding: utf-8 -*-
"""
Created on Tue Oct  3 15:59:00 2023

@author: Matteo Catania
"""


from oemof.network import network as on
from pyomo.core.base.block import SimpleBlock
from pyomo.environ import BuildAction
from pyomo.environ import Constraint

from oemof.solph._plumbing import sequence


class Blending(on.Transformer):
    """A Link object with 1...2 inputs and 1...2 outputs.

    Parameters
    ----------
    conversion_factors : dict
        Dictionary containing conversion factors for conversion of each flow.
        Keys are the connected tuples (input, output) bus objects.
        The dictionary values can either be a scalar or an iterable with length
        of time horizon for simulation.

    Note: This component is experimental. Use it with care.

    Notes
    -----
    The sets, variables, constraints and objective parts are created
     * :py:class:`~oemof.solph.custom.link.LinkBlock`

    """

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)

        self.conversion_factors = {
            k: sequence(v)
            for k, v in kwargs.get("conversion_factors", {}).items()
        }
        
        self.area_limit =kwargs.get("area_limit", 0)
        self.max_percentage_h2 =kwargs.get("max_percentage_h2", 0)

        wrong_args_message = (
            "Component `Link` must have exactly"
            + "2 inputs, 2 outputs, and 2"
            + "conversion factors connecting these."
        )
        assert len(self.inputs) == 2, wrong_args_message
        assert len(self.outputs) == 1, wrong_args_message
        assert len(self.conversion_factors) == 0, wrong_args_message

    def constraint_group(self):
        return BlendingBlock


class BlendingBlock(SimpleBlock):
    r"""Block for the relation of nodes with type
    :class:`~oemof.solph.custom.Link`

    Note: This component is experimental. Use it with care.

    **The following constraints are created:**

    TODO: Add description for constraints
    TODO: Add tests

    """
    CONSTRAINT_GROUP = True

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)

    def _create(self, group=None):
        """Creates the relation for the class:`Link`.

        Parameters
        ----------
        group : list
            List of oemof.solph.custom.Link objects for which
            the relation of inputs and outputs is createdBuildAction
            e.g. group = [link1, link2, link3, ...]. The components inside
            the list need to hold an attribute `conversion_factors` of type
            dict containing the conversion factors for all inputs to outputs.
        """
        if group is None:
            return None

        m = self.parent_block()

        all_inputs = {}
        gas_factor = 0.0645
        h2_factor = 0.215
        # for n in group:
        #     all_inputs[n] = {
        #         k: v for k, v in n.inputs.items()
        #     }
        in_flows = {n: [i for i in n.inputs.keys()] for n in group}
        out_flows = {n: [o for o in n.outputs.keys()] for n in group}   
        

        def _input_output_relation(block):
            for p,t in m.TIMEINDEX:
                for n in group:
                # for n, conversion in all_inputs.items():
                
                #     for cidx, c in conversion.items():
                    a=0
                    b=0
                    for i in in_flows[n]:
                        a =a + m.flow[i, n,p, t]
                        
                    for o in out_flows[n]:
                            b= m.flow[n, o,p, t]
                        

                                                    
                    expr =(a == b) 
                    block.relation.add((n, p, t), (expr))

        self.relation = Constraint(
            [
                (n,p, t)
                for p, t in m.TIMEINDEX
                for n in group
                
            ],
            noruleinit=True, 
        )
        self.relation_build = BuildAction(rule=_input_output_relation)
        
        
                
        def _concentration_relation(block):
           for p,t in m.TIMEINDEX:
               for n in group:
               # for n, conversion in all_inputs.items():
               
               #     for cidx, c in conversion.items():
                   
                   lhs1=0
                   lhs2=0
                   
                   for i in in_flows[n]:
                       # if a ==0:
                       if any(substring in str(i) for substring in ['gas']):
                           lhs1 = m.flow[i,n,p,t]*gas_factor
                           
                       else:
                           lhs2 = m.flow[i,n,p,t]*h2_factor
                          

                   #rhs = n.area_limit
                   rhs = lhs1 +lhs2
                   expr = (lhs2 <= rhs * n.max_percentage_h2[p])
                   block.relation_concentration.add((n,p, t), (expr))


        self.relation_concentration = Constraint(
           [
               (n,p, t)
               for p,t in m.TIMEINDEX
               for n in group
               
           ],
           noruleinit=True, 
       )
        self.relation_concentration_build = BuildAction(rule=_concentration_relation) 
        






