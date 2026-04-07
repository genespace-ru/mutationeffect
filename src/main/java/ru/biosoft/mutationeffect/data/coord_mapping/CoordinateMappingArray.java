package ru.biosoft.mutationeffect.data.coord_mapping;

import ru.biosoft.mutationeffect.data.Interval;

public class CoordinateMappingArray implements CoordinateMapping
{
    protected int[] mapping;
    protected Interval inputBounds;
    protected Interval outputBounds;

    public CoordinateMappingArray(Interval inputBounds, Interval outputBounds)
    {
        this.inputBounds = inputBounds;
        this.outputBounds = outputBounds;
        mapping = new int[inputBounds.getLength()];
        for(int i = 0; i < inputBounds.getLength(); i++)
            mapping[i] = -1;
    }

    @Override
    public int get(int x)
    {
    	checkInputBounds(x);
        return mapping[x - inputBounds.from];
    }

    protected void set(int sourceCoord, int refCoord)
    {
    	checkInputBounds(sourceCoord);
    	if(refCoord != -1 && (refCoord < outputBounds.from || refCoord > outputBounds.to))
    		throw new IllegalArgumentException();
        mapping[sourceCoord - inputBounds.from] = refCoord;
    }

    private void checkInputBounds(int x) {
    	if(x < inputBounds.from || x > inputBounds.to)
    		throw new IllegalArgumentException();
	}
    
	@Override
    public Interval getInputBounds()
    {
        return inputBounds;
    }

	@Override
	public Interval getOutputBounds() {
		return outputBounds;
	}
}