package ru.biosoft.mutationeffect.data.coord_mapping;

import ru.biosoft.mutationeffect.Variant;
import ru.biosoft.mutationeffect.data.Interval;

//Assumes that source coord system is zero based
public class MappingByVariant implements CoordinateMapping {
	
	private Variant v;
	private Interval inputBounds;
	private Interval outputBounds;
	public MappingByVariant(Variant v, int refChrLength)
	{
		this.v = v;
		this.inputBounds = new Interval(0, refChrLength-1);
		this.outputBounds = new Interval(0, refChrLength-1+v.alt.length()-v.ref.length());
	}

	@Override
	//map from pos in reference to pos in alt. sequence
	public int get(int x) {
		if(v.ref.length() == v.alt.length())
			return x;
		if(v.isInsertion())
		{
			if(x <= v.pos)
				return x;
			else
				return x + v.alt.length();
		}else
		{
			if(x < v.pos)
				return x;
			if(x >= v.pos + v.ref.length() )
				return x + v.alt.length() - v.ref.length();
			return -1;
		}
	}

	@Override
	public Interval getInputBounds() {
		return inputBounds;
	}

	@Override
	public Interval getOutputBounds() {
		return outputBounds;
	}

}
