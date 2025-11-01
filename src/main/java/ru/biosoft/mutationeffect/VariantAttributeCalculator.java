package ru.biosoft.mutationeffect;

import java.util.ArrayList;
import java.util.Collections;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

import javax.json.Json;
import javax.json.JsonArray;
import javax.json.JsonArrayBuilder;

//Child classes should override one of calculate or calculateBatch
public abstract class VariantAttributeCalculator {
	public void init(AppContext context) throws Exception {}
	
	//calculate Variant attributes and add them to Result
	//Result can be used in this method to fetch other variant attributes
	public abstract void calculate(Variant v, Result r) throws Exception;
	
	//Sometimes it is more convenient to calculate attributes for all variants at once 
	public void calculateBatch(List<Variant> vs, List<Result> rs) throws Exception
	{
		for (int i = 0; i < vs.size(); i++)
		{
			Variant v = vs.get(i);
			Result r = rs.get(i);
			try {
				checkNoErrorsInDependencies(r);
				calculate(v, r);
			} catch (Exception e) {
				setAttributeError(r, e);
			}
		}
	}
	
	private void setAttributeError(Result r, Exception e) {
		for(String attrName : getCalculatedAttributeNames())
		{
			r.variantAttributes.removeIf(attr->attr.name.equals(attrName));
			VariantAttribute<?> attr = new VariantAttribute<>(attrName, null);
			attr.error = e;
			r.variantAttributes.add(attr);
		}
	}

	public static class Result
	{
		public List<VariantAttribute<?>> variantAttributes = new ArrayList<>();
		public <T> T get(String name)
		{
			VariantAttribute<T> res = null;
			for(VariantAttribute<?> a : variantAttributes)
			{
				if(a.name.equals(name))
				{
					if(res != null)
						throw new IllegalStateException("Duplicate attr " + name);
					res = (VariantAttribute<T>) a;
				}
			}
			if(res == null)
				throw new MissingVariantAttributeException(name);
			return res.getValue();
		}
		
		public <T> List<T> getAll(String name, Class<T> type)
		{
			List<T> results = new ArrayList<>();
			for(VariantAttribute<?> a : variantAttributes)
			{
				if(a.name.equals(name))
					results.add((T) a.getValue());
			}
			return results;
		}
		
		public boolean hasAttr(String name)
		{
			for(VariantAttribute<?> a : variantAttributes)
			{
				if(a.name.equals(name))
					return true;
			}
			return false;
		}
		
		public JsonArray toJSON()
		{
			JsonArrayBuilder arrayBuilder = Json.createArrayBuilder();
			for(VariantAttribute<?> attr : variantAttributes)
				arrayBuilder.add(attr.toJson());
			return arrayBuilder.build();
		}
	}
	
	public abstract String[] getCalculatedAttributeNames();
	
	//Attributes required for this calculator
	protected Set<String> requiredAttributes = new HashSet<>();
	public Set<String> getRequiredAttributes() {
		return requiredAttributes;
	}
	//should be called in init
	protected void require(String attrName) {
		requiredAttributes.add(attrName);
	}
	
	public void checkNoErrorsInDependencies(Result r)
	{
		for(String attrName : requiredAttributes)
		{
			for(VariantAttribute<?> attr : r.variantAttributes)
				if(attr.name.equals(attrName) && attr.error != null)
					throw new MissingVariantAttributeException(attrName);
		}
	}
	
	public static void sortByExecutionOrder(List<VariantAttributeCalculator> list)
	{
		Set<String> readyAttrs = new HashSet<>();
		int i = 0;
		while(i < list.size())
		{
			int iPrev = i;
			for(int j = i; j < list.size(); j++)
			{
				VariantAttributeCalculator calc = list.get(j);
				if(readyAttrs.containsAll(calc.getRequiredAttributes()))
				{
					if (i != j) {
						VariantAttributeCalculator tmp = list.get(i);
						list.set(i, calc);
						list.set(j, tmp);
					}
					i++;
					for(String attr : calc.getCalculatedAttributeNames())
						readyAttrs.add(attr);
				}	
			}	
			if(i == iPrev)
			{
				Set<String> unresolvedDependencies = new HashSet<>();
				for(int j = i; j < list.size(); j++)
				{
					VariantAttributeCalculator calc = list.get(j);
					unresolvedDependencies.addAll( calc.getRequiredAttributes() );
				}
				throw new RuntimeException("Unresolved dependencies: " + unresolvedDependencies);
			}
		}
		
			
	}
	
	public static List<Result> calculateAttributes(List<Variant> variants,
			List<VariantAttributeCalculator> calcs, AppContext context) throws Exception {
		context.getLogger().info("Initializing variant attribute calculators");
		for(VariantAttributeCalculator calc : calcs)
		{
			context.getLogger().info("Initializing " + calc.getClass().getName());
			calc.init(context);
		}
		
		sortByExecutionOrder(calcs);
		context.getLogger().info("Variant attribute calculators execution order:");
		for(VariantAttributeCalculator calc : calcs)
			context.getLogger().info(calc.getClass().getName());
		
		
		
		List<Result> results = new ArrayList<>(variants.size());
		for(int i = 0; i < variants.size(); i++)
			results.add(new Result());
		
		for(VariantAttributeCalculator calc : calcs)
		{
			context.getLogger().info("Calculating variant attributes with " + calc.getClass().getName());
			//TODO: handle batch exceptions (set all results to error)
			calc.calculateBatch(variants, results);
		}

		return results;
	}

	
}
